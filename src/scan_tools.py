"""Parameter grids and continuation of a single HYDROS mode."""
from dataclasses import dataclass, replace

import numpy as np
from numpy.polynomial.polynomial import polyfit, polyval
from scipy.interpolate import PchipInterpolator

if __package__:
    from . import dispersion as dr
else:
    import dispersion as dr


SCAN_VARIABLES = {'kperp', 'kpar', 'k', 'theta', 'beta', 'tau', 'Tpar_Tperp', 'eta', 'nb'}


def _resample(x, y, grid):
    # PCHIP needs increasing knots; keep the requested direction in grid.
    order = -1 if x[0] > x[-1] else 1
    result = PchipInterpolator(x[::order], y[::order])(grid)
    # The last cubic can miss a boundary (e.g. eta=0 or theta=90) by
    # one ulp. Restore the supplied values, never clip to the valid domain.
    result[0] = y[0]
    if len(grid) > 1:
        result[-1] = y[-1]
    return result


def _axis(values, bounds, logarithmic, count):
    if count < 1:
        raise ValueError("A scan needs at least one point")
    if len(values):
        values = dr._real_array(values)
        if len(values) == count:
            return values
        if len(values) == 1:
            return np.full(count, values[0], dtype=float)
        # Unconstrained cubic splines can introduce negative physical inputs.
        return _resample(range(len(values)), values, np.linspace(0, len(values) - 1, count))
    bounds = dr._real_array(bounds)
    if logarithmic:
        if min(bounds) <= 0:
            raise ValueError("A logarithmic scan needs positive bounds")
        return np.geomspace(*bounds, count)
    return np.linspace(*bounds, count)


def _scan_axes(scan_list, scan_list2, scan_range, scan_range2, log, log2,
               precis, precis2, scan_type):
    x = _axis(scan_list, scan_range, log, precis)
    if scan_type == '2d':
        y = _axis(scan_list2, scan_range2, log2, precis2)
        return x, y
    if scan_type != '1d':
        raise ValueError("Unknown scan type: %s" % scan_type)
    if not len(scan_list2):
        return x, None
    if len(scan_list) != len(scan_list2):
        raise ValueError("A paired 1d scan needs two lists of equal length")
    if len(scan_list) == precis or len(scan_list) == 1:
        return x, _axis(scan_list2, scan_range2, log2, precis)
    # A paired 1d scan follows y(x), not a Cartesian product.
    return x, _resample(dr._real_array(scan_list), dr._real_array(scan_list2), x)


def _cartesian(x, y):
    return np.tile(x, len(y)), np.repeat(y, len(x))


def setup_xarray(scan_list, scan_list2, scan_range, scan_range2, log, log2,
                 precis, precis2, scan_type):
    """Legacy helper returning flattened coordinates, not separate axes."""
    x, y = _scan_axes(scan_list, scan_list2, scan_range, scan_range2, log, log2,
                      precis, precis2, scan_type)
    return _cartesian(x, y) if scan_type == '2d' else (x, y)


@dataclass(frozen=True)
class ScanResult:
    """One row per completed requested point; no intermediate retries."""
    variables: tuple
    points: np.ndarray
    roots: tuple
    tracking: tuple
    overlap: np.ndarray
    normalization: int
    requested: int
    failure: str = ""
    failed_point: tuple = ()

    @property
    def complete(self):
        return len(self.roots) == self.requested

    @property
    def frequency(self):
        return np.array([r.frequency for r in self.roots], dtype=complex)

    @property
    def by_over_bz(self):
        return np.array([r.by_over_bz for r in self.roots], dtype=complex)

    @property
    def density_over_bz(self):
        return np.array([r.density_over_bz for r in self.roots], dtype=complex)

    def table(self):
        """The traditional eight columns, but at full precision."""
        second = self.points[:, 1] if len(self.variables) == 2 else np.zeros(len(self.points))
        w, by, dn = self.frequency, self.by_over_bz, self.density_over_bz
        return np.column_stack((self.points[:, 0], second, w.real, w.imag,
                                by.real, by.imag, dn.real, dn.imag))


@dataclass(frozen=True)
class _Step:
    """An internal root and its own geometry, including at a midpoint."""
    point: np.ndarray
    root: dr.Root
    kperp: float
    kpar: float

    @property
    def cyclotron(self):
        return self.root.frequency * self.kpar

    def ambiguous(self):
        return replace(self, root=replace(self.root, status="ambiguous branch"))

    def local_to(self, prior):
        # A small jump in thermal units alone can hide a resonance crossing.
        old = prior.root.frequency
        return (abs(self.root.frequency - old) <= .1 * max(1e-3, abs(old))
                and abs(self.cyclotron - prior.cyclotron) <= .1 * max(1e-3, abs(prior.cyclotron))
                and abs(self.kpar - prior.kpar) <= .1 * prior.kpar)

    def fields(self):
        # k.B = 0. Scale all four components by kperp instead of dividing
        # by a small number when the transverse wave is nearly parallel.
        by, bz, dn = self.root.polarization
        x = self.kperp
        v = np.array([-self.kpar*bz, x*by, x*bz, x*dn])
        return v / np.hypot.reduce(abs(v))


def _predict(history, target, method):
    previous = history[-1].root.frequency
    if not method.startswith('predict') or len(history) == 1:
        return previous
    x = [step.point[0] for step in history]
    if len(set(x)) != len(x):
        return previous
    # Fit around the latest point in units of the local span. Unshifted
    # powers are nearly dependent for narrow angle scans.
    dx = np.asarray(x) - x[-1]
    span = max(abs(dx))
    values = [step.root.frequency for step in history]
    coefficients, (_, rank, _, _) = polyfit(dx/span, values, len(x)-1, full=True)
    if rank != len(x):
        return previous
    with np.errstate(over='ignore', invalid='ignore'):
        guess = polyval((target[0] - x[-1])/span, coefficients)
    return guess if np.isfinite(guess) else previous


def _log_change(a, b):
    if a == b:
        return 0.
    if a == 0 or b == 0:
        return np.inf
    return abs(np.log10(abs(a)) - np.log10(abs(b)))


def _overlap(result, previous):
    return min(1., abs(np.vdot(result.fields(), previous.fields())))


def _continuous(step, prior, dev_limit, cp_limit):
    result, previous = step.root, prior.root
    w, old = result.frequency, previous.frequency
    if abs(w - old) > max(1e-3, .75 * max(abs(w), abs(old))):
        return False
    if _log_change(max(abs(w), 1e-3), max(abs(old), 1e-3)) > dev_limit:
        return False
    overlap = _overlap(step, prior)
    if overlap < .5:
        return False
    # Compare full vectors through a pole of the ratios, or on a
    # nonpropagating branch. Never compare undefined (NaN) ratios.
    if (not result.ratios_valid or not previous.ratios_valid or
            max(abs(w.real), abs(old.real)) < 1e-10):
        return overlap >= .99
    for a, b in ((result.by_over_bz, previous.by_over_bz),
                 (result.density_over_bz, previous.density_over_bz)):
        if _log_change(a, b) > dev_limit:
            return False
        if abs(np.angle(a * b.conjugate())) > cp_limit * 2 * np.pi:
            return False
    return True


def _solve_step(system, point, guess, previous, options, log, method, remaining):
    radius, dev_limit, cp_limit = options

    def attempt(seed):
        if log is not None:
            print("start (internal) =", seed, file=log)
        result = dr._solve(system, seed, log)
        step = _Step(point, result, system.x, system.p)
        # At maximum refinement both halves must still be local. A bad
        # first half would otherwise become the anchor for the second half.
        if result.success and previous and (
                not _continuous(step, previous, dev_limit, cp_limit)
                or (not remaining and method.endswith('-bt') and not step.local_to(previous))):
            if log is not None:
                print("Rejected discontinuous root:", result.frequency, file=log)
            return step.ambiguous()
        return step

    result = attempt(guess)
    if not previous or result.root.success:
        return result, 'primary'

    # At nearly perpendicular propagation a Bernstein frequency stays
    # close to n*Omega_ci, not to the previous thermal frequency.
    seeds = [(previous.cyclotron/system.p, 'cyclotron'),
             (previous.root.frequency, 'previous')]
    if 'ldr' in method and guess.imag < 0:
        seeds.append((complex(guess.real, .75*guess.imag), 'ldr'))
    tried = {guess}
    for seed, kind in seeds:
        if seed in tried:
            continue
        tried.add(seed)
        retry = attempt(seed)
        if retry.root.success:
            return retry, kind
        if retry.root.status == 'ambiguous branch':
            result = retry
    if not radius or remaining:
        return result, 'failed'

    directions = np.exp(1j * np.arange(-4, 4) * np.pi / 4)
    for fraction in (0.1, 0.2, 0.5, 1.):
        trials = guess + fraction * radius * abs(guess) * directions
        scores = np.array([abs(system.scaled(w)[0]) for w in trials])
        if np.any(np.isfinite(scores)):
            retry = attempt(trials[np.nanargmin(scores)])
            if retry.root.success:
                return retry, 'ring'
            if retry.root.status == 'ambiguous branch':
                result = retry
    return result, 'failed'


def _at(plasma, variables, point):
    changes = dict(zip(variables, point))
    if 'nb' in changes:
        cap = changes['nb']
        if not np.isfinite(cap) or not np.isclose(cap, round(cap), rtol=0):
            raise ValueError("nb must be a positive integer")
        changes['nb'] = round(cap)
    return replace(plasma, **changes)


def scan_grid(plasma, axis, values, second=None, paired=False):
    """Expand user-unit axes and validate all requested points before solving."""
    x = dr._real_array(values)
    axes = [(axis, x)]
    if second is not None:
        axes.append((second[0], dr._real_array(second[1])))
    names = tuple(name for name, _ in axes)
    if len(set(names)) != len(names):
        raise ValueError("The scan variables must be distinct")
    for name, v in axes:
        if name not in SCAN_VARIABLES or getattr(plasma, name) is None:
            raise ValueError("Invalid scan variable for this wavevector mode: " + name)
        if v.ndim != 1 or not v.size:
            raise ValueError("Scan axes must be nonempty vectors")
    if paired and (second is None or len(x) != len(axes[1][1])):
        raise ValueError("A paired path needs two equally long axes")
    if second is not None and not paired:
        y = axes[1][1]
        points = np.column_stack(_cartesian(x, y))
    else:
        points = np.column_stack([v for _, v in axes])
    for i, point in enumerate(points):
        try:
            _at(plasma, names, point)
        except ValueError as exc:
            raise ValueError(f"Point {i+1}: {exc}") from exc
    return names, points, len(x)


def scan(plasma, start, axis, values, *, second=None, paired=False,
         method='predict', radius=1., dev_limit=.5, cp_limit=.3, log=None):
    """Continue a mode on an explicit path or rectangular grid. No file I/O."""
    grid = scan_grid(plasma, axis, values, second, paired)
    return track(plasma, complex(start), grid, method, (radius, dev_limit, cp_limit), log)


def validate_tracking(start, method, options):
    base = method[:-3] if method.endswith('-bt') else method
    if base not in ('default', 'predict', 'ldr', 'default-ldr', 'predict-ldr'):
        raise ValueError("Unknown tracking method: " + method)
    if not np.isfinite(start) or not all(np.isfinite(v) and v >= 0 for v in options):
        raise ValueError("Need a finite seed and finite nonnegative tracking options")


def track(plasma, start, grid, method, options, log):
    validate_tracking(start, method, options)
    names, points, width = grid
    depth = 7 if method.endswith('-bt') else 0

    def advance(point, history, remaining):
        state = _at(plasma, names, point)
        factor = state.frequency_scale
        prior = history[-1] if history else None
        if prior and np.array_equal(prior.point, point):
            return prior, 'primary', factor
        system = dr._System(state)
        guess = _predict(history, point, method) if history else start/factor
        result, kind = _solve_step(system, point, guess, prior, options, log,
                                   method, remaining)
        if not prior or not remaining or (result.root.success and result.local_to(prior)):
            return result, kind, factor

        previous = prior.point
        middle = (previous + point) / 2
        if 'nb' in names:
            axis = names.index('nb')
            middle[axis] = round(middle[axis])
        if np.array_equal(middle, previous) or np.array_equal(middle, point):
            return result, kind, factor
        if log is not None:
            print("Backtracking via", middle, "to", point, file=log)
        intermediate, _, _ = advance(middle, history, remaining - 1)
        if not intermediate.root.success:
            if result.root.success:
                result = result.ambiguous()
            return result, 'failed', factor
        retry, _, _ = advance(point, history[-2:] + [intermediate], remaining - 1)
        if result.root.success and retry.root.success:
            if log is not None:
                print("Coarse and refined candidates:", result.root.frequency, retry.root.frequency, file=log)
            return retry, 'refined', factor
        return retry, 'backtrack', factor

    roots, tracking, overlaps, history = [], [], [], []
    failure, failed_point = "", ()
    for i, point in enumerate(points):
        if log is not None:
            print("\nComputing index no.", i + 1, dict(zip(names, point.tolist())), file=log)
        if i and i % width == 0:
            # Seed vertically from the previous row's first point.
            history = [previous_row_start]
        try:
            step, kind, factor = advance(point, history, depth)
            result = step.root
            if not result.success:
                failure = result.status
        except ArithmeticError as exc:
            # Numerical setup (notably a nonfinite Bessel band) can fail
            # before there is a candidate root. Keep the accepted prefix.
            failure = str(exc) or "numerical failure"
        if failure:
            failed_point = tuple(point)
            if log is not None:
                print("Error: Lost root at", point, failure, file=log)
            break
        overlaps.append(_overlap(step, history[-1]) if history else np.nan)
        if i % width == 0:
            previous_row_start = step
            history = []
        # Predictor history always uses internal units, including beta scans.
        if not history or step is not history[-1]:
            history = history[-2:] + [step]
        roots.append(replace(result, frequency=result.frequency*factor,
                             normalization=plasma.normalization))
        tracking.append(kind)
        if log is not None:
            print("Accepted:", roots[-1].frequency, "in output units,", kind,
                  "overlap:", overlaps[-1], "ratios valid:", result.ratios_valid, file=log)
    return ScanResult(names, points[:len(roots)], tuple(roots), tuple(tracking),
                      np.asarray(overlaps), plasma.normalization, len(points),
                      failure, failed_point)


def prepare_grid(settings, scan1, scan2, scan_type):
    """Resolve the first point before validating nominal placeholders."""
    var, nx, bounds, log, values = scan1
    var2, ny, bounds2, log2, values2 = scan2
    x, y = _scan_axes(values, values2, bounds, bounds2, log, log2, nx, ny, scan_type)
    first = dict(settings)
    for name, axis in ((var, x), (var2, y)):
        if axis is not None:
            if name not in SCAN_VARIABLES:
                raise ValueError("Unknown scan variable: " + name)
            first[name] = round(axis[0]) if name == 'nb' else axis[0]
    plasma = dr.from_settings(first)
    second = None if y is None else (var2, y)
    return plasma, scan_grid(plasma, var, x, second, paired=scan_type == '1d' and y is not None)


def prepare_scan(params, scan1, scan2, scan_type, normalization):
    return prepare_grid(dr.legacy_settings(params, normalization), scan1, scan2, scan_type)


def HYDROS(params, start, scan1, scan2, log=1, method='default',
           scan_options=(1., 1000., 1.), outfilename='output.log',
           scanfilename='scan.log', scan_type='1d', normalization=1):
    """Legacy file interface. Return the completed prefix only on failure."""
    if scan_type == 'DR-map':
        factor = dr.from_parameters(params, normalization).frequency_scale
        w, values = dr.PlotDR2d(params, np=(800, 800), cntr=[1.5*factor, -1.5*factor],
                                raxis=3.*factor, iaxis=3.*factor, outfilename=outfilename,
                                normalization=normalization)
        write_2d_scan('DR2d.log', w.real, w.imag, values, normalization)
        return
    plasma, grid = prepare_scan(params, scan1, scan2, scan_type, normalization)
    with open(outfilename, 'w') as logfile:
        result = track(plasma, complex(*start), grid, method, scan_options, logfile)
    write_scan(scanfilename, result)
    if not result.complete:
        return (result.points[:, 0], result.frequency.real, result.frequency.imag,
                result.by_over_bz, result.density_over_bz,
                None if len(result.variables) == 1 else result.points[:, 1])


def write_scan(path, result):
    header = ('var1', 'var2', 'omega', 'gamma', 'Re(dBy/dBz)', 'Im(dBy/dBz)',
              'Re(dn/dBz)', 'Im(dn/dBz)')
    np.savetxt(path, result.table(), fmt='%16.8e', header=' '.join(header))


def write_2d_scan(file, w, g, DR, normalization=2, scaled=False):
    ny, nx = DR.shape
    header = f"omega gamma abs_det normalization={normalization} scaled={int(scaled)} nx={nx} ny={ny}"
    np.savetxt(file, np.column_stack((w.ravel(), g.ravel(), DR.ravel())),
               header=header, fmt='%.16e')
