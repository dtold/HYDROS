"""Analytical HYDROS response and single-point solves. Internal units: rho_i||, k|| v_ti||."""
# Jonathan Cookmeyer and Daniel Told, Summer 2015
from contextvars import ContextVar
from dataclasses import dataclass, fields, replace

import numpy as np
from numpy.linalg import det
from scipy.optimize import root
from scipy.special import cosdg, ive, sindg, wofz


def _real_array(values):
    a = np.asarray(values)
    if a.dtype.kind not in 'iuf':
        raise ValueError("Expected real numeric coordinates")
    return a.astype(float, copy=False)


@dataclass(frozen=True)
class Plasma:
    """One bi-Maxwellian ion population, fluid electrons and an oblique wavevector.

    Supply either (k, theta in degrees) or (kperp, kpar). Normalization 1
    uses d_i and Omega_ci; 2 uses rho_i_parallel and k_parallel v_ti_parallel.
    """
    beta: float = 1.
    tau: float = 1.
    Tpar_Tperp: float = 1.
    gam: float = 1.
    eta: float = 0.
    nb: int = 2000
    k: float = None
    theta: float = None
    kperp: float = None
    kpar: float = None
    normalization: int = 2

    def __post_init__(self):
        supplied = tuple(v is not None for v in (self.k, self.theta, self.kperp, self.kpar))
        if supplied not in ((True, True, False, False), (False, False, True, True)):
            raise ValueError("Supply either k and theta or kperp and kpar")
        # Detach 0-D arrays and promote narrow NumPy types before doing any
        # arithmetic. A frozen dataclass alone does not freeze array contents.
        for field in fields(self):
            value = getattr(self, field.name)
            if value is None and field.name in ('k', 'theta', 'kperp', 'kpar'):
                continue
            a = np.asarray(value)
            integer = field.name in ('normalization', 'nb')
            if a.ndim or a.dtype.kind not in ('iu' if integer else 'iuf'):
                expected = "an integer" if integer else "a real scalar"
                raise ValueError(f"{field.name} must be {expected}")
            object.__setattr__(self, field.name, int(a) if integer else float(a))
        if self.normalization not in (1, 2):
            raise ValueError("normalization must be 1 or 2")
        if self.theta is not None and not 0 < self.theta < 90:
            raise ValueError("HYDROS requires 0 < theta < 90 degrees")
        for name in ("beta", "tau", "Tpar_Tperp", "gam", "nb"):
            value = getattr(self, name)
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
        if not np.isfinite(self.eta) or self.eta < 0:
            raise ValueError("eta must be finite and nonnegative")
        for name, value in zip(("kperp", "kpar"), self.thermal_wavevector):
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")

    @property
    def length_scale(self):
        return np.sqrt(self.beta) if self.normalization == 1 else 1.

    @property
    def thermal_wavevector(self):
        """Components in parallel thermal gyroradius units."""
        scale = self.length_scale
        if self.k is None:
            return self.kperp * scale, self.kpar * scale
        # Degree-aware functions resolve the small complement near 90°.
        k = self.k * scale
        return k * sindg(self.theta), k * cosdg(self.theta)

    @property
    def frequency_scale(self):
        """Multiplier from thermal to requested complex frequency."""
        return self.thermal_wavevector[1] if self.normalization == 1 else 1.

    def internal(self):
        """Export the legacy positional representation, in thermal units."""
        polar = self.k is not None
        x, p = (None, None) if polar else self.thermal_wavevector
        k = self.k * self.length_scale if polar else None
        return [2 if polar else 1, x, p, self.beta, self.tau, self.Tpar_Tperp,
                self.gam, self.eta, self.nb, self.theta, k], self.frequency_scale


@dataclass(frozen=True)
class Root:
    """Frequency and diagnostics. Complex ratios are NaN if dBz is unresolved."""
    frequency: complex
    status: str
    residual: complex
    harmonics_used: int
    harmonic_error: float
    singular_value: float = np.nan
    polarization: tuple = ()
    ratios_valid: bool = False
    polished: bool = False
    normalization: int = 2

    @property
    def success(self):
        return self.status == "accepted"

    @property
    def by_over_bz(self):
        return self.polarization[0]/self.polarization[1] if self.ratios_valid else complex(np.nan, np.nan)

    @property
    def density_over_bz(self):
        return self.polarization[2]/self.polarization[1] if self.ratios_valid else complex(np.nan, np.nan)


def _response(z):
    """Landau Z and X=1+zZ without subtracting nearly equal terms at large z."""
    y = 1j * np.sqrt(np.pi) * wofz(z)
    x = 1 + z*y
    far = np.abs(z) >= 12.
    if far.any():
        u = .5 / z[far]**2
        # X ~ -u(1 + 3u + 15u^2 + ...); next term < 3e-17 relative at 12.
        poly = 1.
        for j in range(23, 1, -2):
            poly = 1 + j*u*poly
        x[far] = -u*poly
        # Reflect the upper half-plane expansion, retaining the Landau term.
        lower = far & (z.imag < 0.)
        q = z[lower]
        x[lower] += 2j*np.sqrt(np.pi)*q*np.exp(-q*q)
        real = far & (z.imag == 0.)
        x[real] += 1j*z[real]*y[real].imag
    return y, x


def _bessel_band(b, cap):
    # The band is fixed while searching in frequency. Never stop on a small
    # pair before a possible resonance. Drop only trailing exact zeros in ive.
    cap = int(cap)
    if not np.isfinite(b) or b <= 0:
        raise FloatingPointError("Invalid scaled Bessel argument")
    gs = ive(np.arange(cap + 2), b)
    if not np.all(np.isfinite(gs)) or gs[0] <= 0:
        raise FloatingPointError("Invalid scaled Bessel coefficients")
    last = min(cap, np.flatnonzero(gs)[-1] + 1)
    return gs[:last+2]


def _harmonic_error(gs, b, w, p):
    """Tail indicator, not a rigorous bound on the error in a frequency.

    For Gamma_n = exp(-b) I_n(b), the full mass and second moment divided
    by b are both one. Also test the first omitted weights, allowing for
    exponential enhancement at an omitted damped resonance.
    """
    cap = len(gs) - 2
    n = np.arange(1., cap + 1)
    mass = gs[0] + 2*np.sum(gs[1:-1])
    moment = 2*np.sum(n*n*gs[1:-1])/b
    edge = gs[cap] + (cap + 1)**2 * gs[cap+1]/b
    if edge:
        # Even a real omitted resonance can amplify its tiny Bessel weight
        # through w*Z. A lower-half-plane pole can also grow exponentially.
        distance = max(0., (cap + 1)/p - abs(w.real))
        # Bound the reflected part of Z separately: the algebraic
        # 1/(1+distance) attenuation does not apply to exp(-z**2).
        reflected = 2*np.sqrt(np.pi)*np.exp(min(w.imag, 0.)**2 - distance**2)
        edge *= max(1., abs(w) / (1 + distance), abs(w)*reflected)
    return max(abs(1-mass), abs(1-moment), edge)


def _matrix(w, beta, tau, A, x, p, gam, eta, gs, omit=None):
    """Analytical ion response at positive x=kperp*rho and p=kpar*rho.

    Reindex shifted terms by their *resonant* harmonic n before adding
    them. In particular P contains n^2 Gamma_n / b, not the difference
    of O(1) sums divided by p. The n=0 contribution then vanishes exactly.
    """
    a = (A-1.)/A
    h = gam/(2*tau)
    b = x*x/(2*A)
    k2 = x*x+p*p
    g = gs[1:-1]
    n = np.arange(1., len(g)+1)
    d = .5*(gs[2:]+gs[:-2])-g  # Gamma'_n
    d0 = gs[1]-gs[0]
    t = n/p
    Y, X = _response(np.r_[w, w-t, w+t])
    if omit is not None:
        # Background for the map determinant: set Z_n=0 but keep X_n=1.
        indices = np.where(omit >= 0, omit, len(n) - omit)
        Y[indices], X[indices] = 0., 1.
    yp, ym = np.split(Y[1:], 2)
    xp, xm = np.split(X[1:], 2)
    ye, yo = yp+ym, yp-ym
    xe, xo = xp+xm, xp-xm

    # Even/odd pairs from Y=(X-1)/z. Avoid losing a small pair sum or
    # difference to cancellation far from either cyclotron pole.
    far = abs(w) < .5*t
    r = w/t[far]
    ye[far] = (r*(2-xe[far])-xo[far]) / (t[far]*(1-r*r))
    high = abs(w) > 2*t
    if high.any():
        r = t[high]/w
        yo[high] = (xo[high]+r*(xe[high]-2))/(w*(1-r*r))

    # C_n = w Y_n - a X_n; B_n = 1 + C_n = (n/p) Y_n + X_n/A.
    ce, co = w*ye-a*xe, w*yo-a*xo
    c0 = w*Y[0]-a*X[0]
    be = t*yo+xe/A
    F = np.sum((n*n*g/b)*ce)
    L = np.sum(n*g*co)
    T = d0*c0+np.sum(d*ce)
    V = d0*X[0]/A+np.sum(d*be)
    J = gs[0]*X[0]+A*np.sum(g*be)
    K = w-np.sum(t*d*co)
    if abs(w*p) < .5:
        # Subtract the leading 2w from each t*co, summing its coefficient
        # by telescoping. Keep the finite-band endpoint Gamma_N-Gamma_(N+1).
        r = w/t
        delta = w*(2*r*r-xe-r*xo)/(1-r*r) - a*t*xo
        lead = 1+d0
        if b < 1.e-3:
            lead = b*(1.5+b*(-1.25+b*(35/48+b*(-21/64+b*(77/640)))))
        K = w*(lead+gs[-2]-gs[-1])-np.sum(d*delta)

    M = K+1j*eta*(k2-x*x*V)/p
    N = 1j*(k2/beta-F+2*b*T)/x
    O = 1j*h*x*V
    P = (1j*(p*p/beta-F)+2*eta*A*L)/p
    Q = (-p*K-1j*eta*k2)/x
    R = -2*A*h*L/x
    S = -2j*A*L/(p*x)+2*eta*x*J/p
    U = -1-2*h*J
    return np.array([[M, N, O], [P, Q, R], [S, T, U]])


class _System:
    """One set of physical inputs and its fixed Bessel band."""
    def __init__(self, plasma):
        self.x, self.p = plasma.thermal_wavevector
        self.beta, self.tau, self.A = plasma.beta, plasma.tau, plasma.Tpar_Tperp
        self.gam, self.eta = plasma.gam, plasma.eta
        self.b = self.x**2/(2*self.A)
        self.gs = _bessel_band(self.b, plasma.nb)

    def matrix(self, w, omit=None):
        return _matrix(w, self.beta, self.tau, self.A, self.x, self.p,
                       self.gam, self.eta, self.gs, omit)

    def map_determinant(self, w, scaled):
        """Evaluate the determinant without changing the physical matrix."""
        raw = self.matrix(w)
        norms = np.hypot.reduce(abs(raw), axis=1)
        if w.imag < -3:
            # Separate exponentially amplified harmonics before their
            # nearly parallel rows lose the subdominant response.
            cap = len(self.gs) - 2
            n = np.arange(-cap, cap + 1)
            z = w - n/self.p
            large = (w.imag**2 - z.real**2 > 9) & (self.gs[abs(n)] > 0)
            if np.any(large):
                self._eliminate_resonance(raw, w, n[large], z[large])
        return det(raw / norms[:, None] if scaled else raw)

    def _eliminate_resonance(self, raw, w, n, z):
        """Apply determinant-preserving row operations before summation.

        For each signed n, let v be the contribution proportional to Z_n
        in row 3. Row 2 then contributes n*v/x, and row 1 contributes
        -i*b*(Gamma'_r/Gamma_r)*v/x plus a term in the middle entry.
        Use Gamma'_r/Gamma_r = r/b + u - 1, r = |n|, to cancel these
        terms analytically even for adjacent resonances at small b.
        """
        r, b, x, A = abs(n), self.b, self.x, self.A
        g = self.gs[r]
        u = self.gs[r+1] / g
        c = g * (w - (A-1)/A*z) * (1j*np.sqrt(np.pi)*wofz(z))
        v = c[:, None] * np.column_stack((
            2*A*(self.eta*x - 1j*n/x)/self.p,
            r/b + u - 1,
            np.full(len(n), -A*self.gam/self.tau)))

        # Eliminate the largest contribution m from both transverse rows.
        # R2 -= m R3 / x; R1 += i sign(m) R2_original + i b (u_m-1) R3 / x.
        weights = np.max(abs(v), axis=1)
        j = np.argmax(weights)
        if weights[j] < .1*np.max(abs(raw[2])):
            return  # Large Z alone need not overcome a tiny Bessel weight.
        m = n[j]
        # Either sign eliminates m=0. Choose the side of the adjacent pole.
        sign = np.sign(m) if m else np.sign(w.real)
        bg = self.matrix(w, omit=n)
        raw[1] = bg[1] - (m/x)*bg[2] + ((n-m)/x) @ v
        raw[0] = bg[0] + 1j*sign*bg[1] + 1j*b*(u[j]-1)/x*bg[2]
        raw[0] -= (1j*(r-sign*n + b*(u-u[j]))/x) @ v
        raw[0, 1] += 1j*np.sum(c*(2*r*u + b*(u*u-1)))/x

    def scaled(self, w):
        invalid = complex(np.nan, np.nan), None, None
        if not np.isfinite(w) or w.imag < -20:
            return invalid
        try:
            # Exploratory steps can overflow the plasma dispersion function.
            with np.errstate(all='ignore'):
                raw = self.matrix(w)
                norms = np.hypot.reduce(abs(raw), axis=1)
                if not np.all(np.isfinite(norms)) or np.any(norms == 0):
                    return invalid
                scaled = raw / norms[:, None]
                return det(scaled), scaled, norms
        except (FloatingPointError, OverflowError, ZeroDivisionError):
            return invalid

    def objective(self, x):
        residual = self.scaled(complex(*x))[0]
        if not np.isfinite(residual):
            return [1e9, 1e9]
        return [residual.real, residual.imag]


def _local_zero(omega, value, norms, matrix_at):
    """Check that the raw determinant varies like a resolved simple zero.

    Freeze the row scales. Four samples must look like an affine image of
    a small square, with its zero near the candidate (not a flat trough).
    This is a numerical resolution check, not a proof of uniqueness.
    """
    # Do not let a large real frequency put the imaginary probes many
    # thermal resonance widths away from the candidate.
    step = min(.01, 1e-6 * max(1., abs(omega)))
    directions = np.array([1., 1j, -1., -1j])
    # A nearby second root can bend the determinant across the square.
    # Shrink only for curvature and require a consistent derivative.
    previous = None
    for level in range(7):
        radius = step / 4**level
        if radius <= 64 * np.spacing(abs(omega)):
            return False
        try:
            with np.errstate(all='ignore'):
                probes = np.array([matrix_at(omega + radius*z) / norms[:, None]
                                   for z in directions])
                ring = det(probes)
                # Hadamard scale for roundoff in the sampled determinants.
                # An absolute floor would reject well-resolved small columns.
                scale = np.hypot.reduce(abs(probes), axis=1).prod(axis=1).max()
        except (FloatingPointError, OverflowError, ZeroDivisionError):
            return False
        if not np.all(np.isfinite(ring)) or not np.isfinite(scale):
            return False
        slope = np.mean(ring / directions)  # radius * D'(omega)
        if not np.isfinite(slope) or abs(slope) <= 64*np.finfo(float).eps*scale:
            return False
        if abs(value) > 1e-3 * abs(slope):
            return False
        if previous is not None and abs(4*slope - previous) > .1*abs(previous):
            return False
        if np.max(abs(ring - value - slope * directions)) <= .1 * abs(slope):
            return True
        previous = slope
    return False


def _solve(system, seed, log=None):
    """Solve in internal units. No shared mutable state or implicit files."""
    if not np.isfinite(seed):
        raise ValueError("Initial frequency must be finite")
    scale = max(abs(seed), 1.)
    initial = np.array([seed.real, seed.imag]) / scale
    for attempt in range(2):
        solution = root(lambda x: system.objective(x * scale), initial,
                        method='hybr', tol=1e-11)
        w = complex(*solution.x) * scale
        residual, scaled, norms = system.scaled(w)
        if log is not None:
            print("Candidate:", w, "row-normalized residual:", residual,
                  "evaluations:", solution.nfev, solution.message, file=log)
        if solution.success and abs(residual) <= 1e-10:
            break
        if attempt or not np.isfinite(residual) or abs(residual) > 1e-6:
            break
        initial = solution.x

    tail = _harmonic_error(system.gs, system.b, w, system.p) if scaled is not None else np.inf
    result = Root(complex(np.nan, np.nan), "unresolved", residual, len(system.gs)-2,
                  tail, polished=bool(attempt))
    if log is not None:
        print("Maximum harmonic:", result.harmonics_used, "tail indicator:", tail, file=log)
    if scaled is None or not np.isfinite(residual):
        return result
    if not np.isfinite(tail) or tail > 1e-12:
        return replace(result, status="insufficient harmonics: increase nb")
    if not solution.success or abs(residual) > 1e-10:
        return result
    if not _local_zero(w, residual, norms, system.matrix):
        return replace(result, status="no resolved local zero")

    # Last row of V^H, conjugated, is the unit right singular vector.
    try:
        _, singular_values, vh = np.linalg.svd(scaled)
    except np.linalg.LinAlgError:
        return replace(result, status="polarization SVD failed")
    result = replace(result, singular_value=singular_values[-1])
    if singular_values[-1] > 1e-10:
        return replace(result, status="polarization residual too large")
    vector = vh[-1].conj()
    reliable = True
    if abs(vector[2]) > .99:
        # In a nearly parallel acoustic mode a tiny density-equation
        # residual can swamp Bz. Use the transverse equations at unit
        # density and verify the resulting vector against all three rows.
        transverse = np.cross(scaled[0], scaled[1])
        norm = np.linalg.norm(transverse)
        reliable = bool(norm and np.linalg.norm(scaled @ (transverse/norm)) <= 1e-10)
        if reliable:
            vector = transverse/norm
    return replace(result, frequency=w, status="accepted", polarization=tuple(vector),
                   ratios_valid=bool(reliable and abs(vector[1]) > 1e-14))


def solve(plasma, start):
    """Solve near a complex seed in the plasma's selected frequency units."""
    factor = plasma.frequency_scale
    try:
        result = _solve(_System(plasma), complex(start)/factor)
    except ArithmeticError as exc:
        result = Root(complex(np.nan, np.nan), str(exc) or "numerical failure",
                      complex(np.nan, np.nan), 0, np.inf)
    return replace(result, frequency=result.frequency*factor, normalization=plasma.normalization)


def matrix(plasma, frequency):
    """Raw 3x3 matrix at the supplied frequency, without changing any state."""
    factor = plasma.frequency_scale
    return _System(plasma).matrix(complex(frequency)/factor)


def dispersion_map(plasma, real, imag, *, scaled=False, log=None):
    """Return a complex frequency grid and determinant magnitudes, shape (ny, nx)."""
    factor = plasma.frequency_scale
    x, y = _real_array(real), _real_array(imag)
    if any(v.ndim != 1 or not v.size or not np.all(np.isfinite(v)) for v in (x, y)):
        raise ValueError("Map axes must be nonempty finite vectors")
    grid = x[None, :] + 1j*y[:, None]
    values = np.full(grid.shape, np.nan)
    try:
        system = _System(plasma)
    except ArithmeticError as exc:
        if log is not None:
            print("Map setup failed:", exc, file=log)
        return grid, values
    # A raw determinant can overflow even with finite scaled rows.
    # Mask individual unresolvable samples instead of losing the entire map.
    with np.errstate(all='ignore'):
        for index, frequency in np.ndenumerate(grid):
            w = frequency/factor
            try:
                if w.imag < -20 or _harmonic_error(system.gs, system.b, w, system.p) > 1e-12:
                    continue
                value = system.map_determinant(w, scaled)
                values[index] = abs(value) if np.isfinite(value) else np.nan
            except ArithmeticError:
                continue
    return grid, values


# Legacy standalone API used by FIDEL-EM. The new API above reads neither
# the last exported matrix nor the optional per-context legacy log.
_legacy_log = ContextVar("hydros_log", default=None)


def init(params, outfile_obj):
    _legacy_log.set(outfile_obj)


def init_params(params, silent=False):
    from_parameters(params, 2)


def _dispersion_matrix(omega, beta, tau, Tpar_Tperp, kperp, kpar, gam, eta, nb, theta, k):
    plasma = Plasma(beta, tau, Tpar_Tperp, gam, eta, nb, kperp=kperp, kpar=kpar)
    return matrix(plasma, omega)


def dispersion_relation_analytical(*args, **kwargs):
    global mat
    mat = _dispersion_matrix(*args, **kwargs)
    return det(mat)


DR = dispersion_relation_analytical


def DR_point(params, x, normalized=False):
    system = _System(from_parameters(params, 2))
    w = complex(*x)
    if normalized and w.imag < -20:
        return np.inf
    with np.errstate(all='ignore'):
        value = system.map_determinant(w, normalized)
    return abs(value) if np.isfinite(value) else np.inf


def DR_Solve(params, start):
    """Legacy six-tuple, always in internal units, with the scaled residual."""
    global mat
    log = _legacy_log.get()
    system = _System(from_parameters(params, 2))
    result = _solve(system, complex(*start), log)
    if not result.success:
        if log is not None:
            print("Rejected:", result.status, file=log)
        return None, None, None, None, 0, result.residual
    mat = system.matrix(result.frequency)
    return (result.frequency.real, result.frequency.imag, result.by_over_bz,
            result.density_over_bz, 1, result.residual)


def legacy_settings(params, normalization):
    """Translate the legacy list once, before applying scan overrides."""
    mode, x, p, beta, tau, ratio, gam, eta, nb, theta, k = params
    return dict(wavevector_mode=mode, kperp=x, kpar=p, beta=beta, tau=tau,
                Tpar_Tperp=ratio, gam=gam, eta=eta, nb=nb, theta=theta,
                k=k, normalization=normalization)


def from_settings(settings):
    """Use only the active wavevector and let Plasma supply its defaults."""
    mode = settings.get('wavevector_mode', 2)
    if mode not in (1, 2):
        raise ValueError("wavevector_mode must be 1 or 2")
    inactive = ('theta', 'k') if mode == 1 else ('kperp', 'kpar')
    return Plasma(**{f.name: settings[f.name] for f in fields(Plasma)
                     if f.name in settings and f.name not in inactive})


def from_parameters(params, normalization):
    return from_settings(legacy_settings(params, normalization))


def PlotDR2d(params, np=(100, 100), cntr=(0, -1), raxis=3., iaxis=3.,
             outfilename='output.log', normalization=2):
    from numpy import linspace
    plasma = from_parameters(params, normalization)
    real = linspace(cntr[0]-raxis/2, cntr[0]+raxis/2, np[0])
    imag = linspace(cntr[1]-iaxis/2, cntr[1]+iaxis/2, np[1])
    with open(outfilename, 'w') as log:
        print("Raw determinant map:", np, "normalization:", normalization, file=log)
        return dispersion_map(plasma, real, imag, log=log)
