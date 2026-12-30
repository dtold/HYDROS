# Author: Jonathan Cookmeyer, Daniel Told
# Summer 2015

from __future__ import division,absolute_import,print_function,unicode_literals #for Python 2.7

#from pylab import *
from scipy.special import wofz,ive
from scipy.optimize import root

from numpy import tile,linspace,repeat,empty,sqrt,pi
from numpy.linalg import det
#from matplotlib.pyplot import contourf,colorbar,show
#import matplotlib.pyplot as plt
import numpy as np

#Define plasma dispersion function (scaling factor 1j*sqrt(pi) is multiplied separately
#for performance reasons)
def Z(zeta):
    return wofz(zeta)

#Initialize some variables only once
def init(params,outfile_obj):
    global first, first_info, sqrtpi1j, outfile, warned_Bessel
    #make outfile global for this module
    outfile=outfile_obj
    first=True
    first_info=[]

    sqrtpi1j=1j*sqrt(pi)
    warned_Bessel=0.

def _validate(beta, tau, ratio, x, z, gam, eta, nb):
    for name, value in (("beta", beta), ("tau", tau), ("Tpar_Tperp", ratio),
                        ("kperp", x), ("kpar", z), ("gam", gam)):
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")
    if not np.isfinite(eta) or eta < 0:
        raise ValueError("eta must be finite and nonnegative")
    if not isinstance(nb, (int, np.integer)) or nb < 1:
        raise ValueError("nb must be a positive integer")


def wavevector(params):
    if params[0] == 2:
        if not 0 < params[9] < 90:
            raise ValueError("HYDROS requires 0 < theta < 90 degrees")
        angle = params[9] * pi / 180
        return params[10] * np.sin(angle), params[10] * np.cos(angle)
    if params[0] != 1:
        raise ValueError("wavevector_mode must be 1 or 2")
    return params[1], params[2]


def internal_parameters(params, normalization):
    """Return a validated copy and the multiplier from internal to user frequency."""
    if normalization not in (1, 2):
        raise ValueError("normalization must be 1 or 2")
    p = list(params)
    x, z = wavevector(p)
    _validate(*p[3:6], x, z, *p[6:9])
    if normalization == 2:
        return p, 1.
    # rho_parallel / d_i = sqrt(beta_parallel). eta always uses thermal units.
    for index in ((1, 2) if p[0] == 1 else (10,)):
        p[index] *= np.sqrt(p[3])
    return p, wavevector(p)[1]


def init_params(params,silent=False):
    global kperp,kpar,beta,tau,Tpar_Tperp,gam,eta,nb,theta,k,first
    first=True
    wavevector_mode=params[0]
    kperp, kpar = wavevector(params)
    _validate(*params[3:6], kperp, kpar, *params[6:9])
    beta=params[3]
    tau=params[4]
    Tpar_Tperp=params[5]
    gam=params[6] #1 or 5/3
    eta=params[7]
    # discretization parameters
    nb=params[8] #how far to take sum
    theta=params[9]
    k=params[10]
    if wavevector_mode==2:
        if not silent: print('Running with k_par=%7.4g and k_perp=%7.4g.' %(kpar,kperp),file=outfile)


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
    if w.imag < 0 and edge:
        distance = max(0., (cap + 1)/p - abs(w.real))
        if distance < -w.imag:
            edge *= np.exp(w.imag**2 - distance**2)
    return max(abs(1-mass), abs(1-moment), edge)


def _matrix(w, beta, tau, A, x, p, gam, eta, gs):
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


def _dispersion_matrix(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k):
    global mat
    gs = _bessel_band(kperp**2/(2*Tpar_Tperp), nb)
    mat = _matrix(omega, beta, tau, Tpar_Tperp, kperp, kpar, gam, eta, gs)
    return mat


def dispersion_relation_analytical(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k):
    _validate(beta, tau, Tpar_Tperp, kperp, kpar, gam, eta, nb)
    return det(_dispersion_matrix(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k))


def DR(*arg):
    return dispersion_relation_analytical(*arg)


def _normalized(omega):
    """Return the row-scaled determinant and the very same matrix for the SVD."""
    invalid = complex(np.nan, np.nan), None
    if not np.isfinite(omega) or omega.imag < -20:
        return invalid
    try:
        # Exploratory steps can overflow the plasma dispersion function.
        with np.errstate(all='ignore'):
            matrix = _dispersion_matrix(omega, beta, tau, Tpar_Tperp, kperp,
                                        kpar, gam, eta, nb, theta, k)
            norms = np.linalg.norm(matrix, axis=1)
            if not np.all(np.isfinite(norms)) or np.any(norms == 0):
                return invalid
            scaled = matrix / norms[:, None]
            return det(scaled), scaled
    except (FloatingPointError, OverflowError, ZeroDivisionError):
        return invalid


def DR_RF(x):
    residual, _ = _normalized(complex(*x))
    if not np.isfinite(residual):
        return [1e9, 1e9]
    return [residual.real, residual.imag]


def DR_1d(x):
	omega=x
	out=DR(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k)
	return out.real

def DR_point(params, x, normalized=False):
    """Magnitude of the raw determinant, or the scaled one for recovery probes."""
    init_params(params, True)
    omega = complex(*x)
    if normalized:
        residual, _ = _normalized(omega)
        return abs(residual) if np.isfinite(residual) else np.inf
    return abs(DR(omega,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k))


def _local_zero(omega, value, norms, matrix_at):
    """Check that the raw determinant varies like a resolved simple zero.

    Freeze the row scales. Four samples must look like an affine image of
    a small square, with its zero near the candidate (not a flat trough).
    This is a numerical resolution check, not a proof of uniqueness.
    """
    step = 1e-6 * max(1., abs(omega))
    directions = np.array([1., 1j, -1., -1j])
    try:
        with np.errstate(all='ignore'):
            ring = np.array([det(matrix_at(omega + step*z) / norms[:, None])
                             for z in directions])
    except (FloatingPointError, OverflowError, ZeroDivisionError):
        return False
    if not np.all(np.isfinite(ring)):
        return False
    slope = np.mean(ring / directions)  # step * D'(omega)
    if not abs(slope) or abs(value) > 1e-3 * abs(slope):
        return False
    return np.max(abs(ring - value - slope * directions)) <= .1 * abs(slope)


def DR_Solve(params, start):
    """Solve for a complex frequency; the last return value is the scaled residual."""
    init_params(params)
    initial = np.asarray(start, dtype=float)
    if initial.shape != (2,) or not np.all(np.isfinite(initial)):
        raise ValueError("start must be a finite [frequency, growth rate] pair")
    scale = max(abs(complex(*initial)), 1.)
    for attempt in range(2):
        solution = root(lambda x: DR_RF(x * scale), initial / scale,
                        method='hybr', tol=1e-11)
        omega = complex(*solution.x) * scale
        residual, matrix = _normalized(omega)
        if solution.success and abs(residual) <= 1e-10:
            break
        if attempt or not np.isfinite(residual) or abs(residual) > 1e-6:
            break
        print("Retrying from nearby candidate", omega, file=outfile)
        initial = solution.x * scale
    failure = None, None, None, None, 0, residual
    print("Solver:", solution.message, "evaluations:", solution.nfev, file=outfile)
    print("Candidate:", omega, "row-normalized residual:", residual, file=outfile)
    if not solution.success or not np.isfinite(residual) or abs(residual) > 1e-10:
        print("Rejected: solver or normalized residual check failed", file=outfile)
        return failure

    b = kperp*kperp/(2*Tpar_Tperp)
    gs = _bessel_band(b, nb)
    tail = _harmonic_error(gs, b, omega, kpar)
    print("Maximum harmonic:",len(gs)-2,"tail indicator:",tail,file=outfile)
    if not np.isfinite(tail) or tail > 1e-12:
        print("Rejected: insufficient harmonic cap; increase nb",file=outfile)
        return failure

    def matrix_at(w):
        return _dispersion_matrix(w, beta, tau, Tpar_Tperp, kperp, kpar,
                                  gam, eta, nb, theta, k)

    global mat
    candidate = mat
    resolved = _local_zero(omega, residual, np.linalg.norm(candidate, axis=1), matrix_at)
    mat = candidate
    if not resolved:
        print("Rejected: no resolved local zero", file=outfile)
        return failure

    # Last row of V^H, conjugated, is the unit right singular vector for
    # the smallest singular value. Row scaling preserves the null space.
    try:
        _, singular_values, vh = np.linalg.svd(matrix)
    except np.linalg.LinAlgError:
        print("Could not resolve the mode polarization", file=outfile)
        return failure
    print("Smallest singular value:", singular_values[-1], file=outfile)
    # A small determinant can reflect two moderately small singular values.
    # Require the unit polarization itself to satisfy the scaled equations.
    if singular_values[-1] > 1e-10:
        print("Rejected: polarization residual too large", file=outfile)
        return failure
    vector = vh[-1].conj()
    if abs(vector[2]) > .99:
        # In a nearly parallel acoustic mode a tiny density-equation
        # residual can swamp Bz. Solve the transverse equations at unit
        # density, then verify the resulting vector against all three rows.
        transverse = np.cross(matrix[0], matrix[1])
        norm = np.linalg.norm(transverse)
        if norm and np.linalg.norm(matrix @ (transverse/norm)) <= 1e-10:
            vector = transverse/norm
    by, bz, density = vector
    if abs(bz) <= 1e-14:
        print("Frequency resolved but dBz ratios are unreliable", file=outfile)
        return omega.real, omega.imag, np.nan, np.nan, 1, residual
    return omega.real, omega.imag, by / bz, density / bz, 1, residual


def PlotDR2d(params,np=(100,100),cntr=[0,-1],raxis=3.,iaxis=3.,outfilename='output.log', normalization=2):
    global kperp,beta,nb,theta,first
    params, factor = internal_parameters(params, normalization)
    outfile=open(outfilename,'w')
    init(params,outfile)
    init_params(params)

    xmin = cntr[0] - raxis/2; xmax = cntr[0] + raxis/2
    ymin = cntr[1] - iaxis/2; ymax = cntr[1] + iaxis/2
    arr1 = tile(linspace(xmin, xmax, np[0]), np[1])
    arr2 = repeat(linspace(ymin, ymax, np[1]), np[0])
    omega_out = (arr1 + 1j * arr2).reshape(np[1], np[0])
    omega = (arr1 + 1j * arr2)


    DR2d=empty((np[0]*np[1]),dtype=float)
    for i in range((np[0]*np[1])):
        if (i % np[0])==0:
            print('Computing line ', int(i/np[0])+1, 'of', np[1],file=outfile)
            outfile.flush()
        DR2d[i] = abs(DR(omega[i]/factor,beta,tau,Tpar_Tperp,kperp,kpar,gam,eta,nb,theta,k))
    outfile.close()
    DRout = DR2d.reshape(np[1], np[0])

    return omega_out,DRout
