"""Parameter grids and continuation of a single HYDROS mode."""
from dataclasses import dataclass, replace

import numpy as np
from numpy.polynomial.polynomial import polyfit, polyval
from scipy.interpolate import PchipInterpolator

if __package__:
    from . import dispersion as dr
else:
    import dispersion as dr


PARAMETER = {'kperp': 1, 'kpar': 2, 'beta': 3, 'tau': 4, 'Tpar_Tperp': 5,
             'eta': 7, 'nb': 8, 'theta': 9, 'k': 10}


def _axis(values, bounds, logarithmic, count):
    if count < 1:
        raise ValueError("A scan needs at least one point")
    if len(values):
        if len(values) == count:
            return np.asarray(values, dtype=float)
        if len(values) == 1:
            return np.full(count, values[0], dtype=float)
        # Unconstrained cubic splines can introduce negative physical inputs.
        spline = PchipInterpolator(range(len(values)), values)
        return spline(np.linspace(0, len(values) - 1, count))
    if logarithmic:
        if min(bounds) <= 0:
            raise ValueError("A logarithmic scan needs positive bounds")
        return np.logspace(np.log10(bounds[0]), np.log10(bounds[1]), count)
    return np.linspace(*bounds, count)


def setup_xarray(scan_list, scan_list2, scan_range, scan_range2, log, log2,
                 precis, precis2, scan_type):
    x = _axis(scan_list, scan_range, log, precis)
    if scan_type == '2d':
        y = _axis(scan_list2, scan_range2, log2, precis2)
        return np.tile(x, len(y)), np.repeat(y, len(x))
    if scan_type != '1d':
        raise ValueError("Unknown scan type: %s" % scan_type)
    if not len(scan_list2):
        return x, None
    if len(scan_list) != len(scan_list2):
        raise ValueError("A paired 1d scan needs two lists of equal length")
    if len(scan_list) == precis or len(scan_list) == 1:
        return x, _axis(scan_list2, scan_range2, log2, precis)
    # A paired 1d scan follows y(x), not a Cartesian product.
    if scan_list[0] > scan_list[-1]:
        scan_list, scan_list2 = scan_list[::-1], scan_list2[::-1]
    spline = PchipInterpolator(scan_list, scan_list2)
    return x, spline(x)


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


def _predict(history, target, method):
    guess = history[-1][1].frequency
    if method.startswith('predict') and len(history) > 1:
        x = [point[0] for point, result in history]
        if len(set(x)) == len(x):
            values = [result.frequency for point, result in history]
            guess = polyval(target[0], polyfit(x, values, len(x) - 1))
    if 'ldr' in method and guess.imag < 0:
        guess = complex(guess.real, .75 * guess.imag)
    return guess


def _log_change(a, b):
    if a == b:
        return 0.
    if a == 0 or b == 0:
        return np.inf
    return abs(np.log10(abs(a)) - np.log10(abs(b)))


def _overlap(result, previous):
    return min(1., abs(np.vdot(result.polarization, previous.polarization)))


def _continuous(result, previous, dev_limit, cp_limit):
    w, old = result.frequency, previous.frequency
    if abs(w - old) > max(1e-3, .75 * max(abs(w), abs(old))):
        return False
    if _log_change(max(abs(w), 1e-3), max(abs(old), 1e-3)) > dev_limit:
        return False
    overlap = _overlap(result, previous)
    if overlap < .5:
        return False
    # Compare full vectors through a pole of the ratios, or on a
    # nonpropagating branch. Never compare undefined (NaN) ratios.
    if (not result.ratios_valid or not previous.ratios_valid or
            max(abs(w.real), abs(old.real)) < 1e-3):
        return overlap >= .99
    for a, b in ((result.by_over_bz, previous.by_over_bz),
                 (result.density_over_bz, previous.density_over_bz)):
        if _log_change(a, b) > dev_limit:
            return False
        if abs(np.angle(a * b.conjugate())) > cp_limit * 2 * np.pi:
            return False
    return True


def _solve_step(system, guess, history, options, log, allow_rings):
    radius, dev_limit, cp_limit = options
    previous = history[-1][1] if history else None

    def attempt(seed):
        if log is not None:
            print("start (internal) =", seed, file=log)
        result = dr._solve(system, seed, log)
        if result.success and previous and not _continuous(result, previous, dev_limit, cp_limit):
            if log is not None:
                print("Rejected discontinuous root:", result.frequency, file=log)
            return replace(result, status="ambiguous branch")
        return result

    result = attempt(guess)
    if result.success or not previous:
        return result, 'primary'
    if guess != previous.frequency:
        retry = attempt(previous.frequency)
        if retry.success:
            return retry, 'previous'
        if retry.status == 'ambiguous branch':
            result = retry
    if not radius or not allow_rings:
        return result, 'failed'

    directions = np.exp(1j * np.arange(-4, 4) * np.pi / 4)
    for fraction in (0.1, 0.2, 0.5, 1.):
        trials = guess + fraction * radius * abs(guess) * directions
        scores = np.array([abs(system.scaled(w)[0]) for w in trials])
        if np.any(np.isfinite(scores)):
            retry = attempt(trials[np.nanargmin(scores)])
            if retry.success:
                return retry, 'ring'
            if retry.status == 'ambiguous branch':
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
    x = np.asarray(values, dtype=float)
    axes = [(axis, x)]
    if second is not None:
        axes.append((second[0], np.asarray(second[1], dtype=float)))
    names = tuple(name for name, _ in axes)
    if len(set(names)) != len(names):
        raise ValueError("The scan variables must be distinct")
    for name, v in axes:
        if name not in PARAMETER or getattr(plasma, name) is None:
            raise ValueError("Invalid scan variable for this wavevector mode: " + name)
        if v.ndim != 1 or not v.size:
            raise ValueError("Scan axes must be nonempty vectors")
    if paired and (second is None or len(x) != len(axes[1][1])):
        raise ValueError("A paired path needs two equally long axes")
    if second is not None and not paired:
        y = axes[1][1]
        points = np.column_stack((np.tile(x, len(y)), np.repeat(y, len(x))))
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
    depth = 3 if method.endswith('-bt') else 0

    def advance(point, history, remaining):
        params, factor = _at(plasma, names, point).internal()
        guess = _predict(history, point, method) if history else start/factor
        result, kind = _solve_step(dr._System(params), guess, history, options,
                                   log, allow_rings=not remaining)
        if not history or not remaining:
            return result, kind, factor
        # A large jump can pass all local tests on a different branch,
        # even with excellent polarization overlap. Prefer shorter steps.
        old = history[-1][1].frequency
        if result.success and abs(result.frequency - old) <= .1 * max(1e-3, abs(old)):
            return result, kind, factor

        previous = history[-1][0]
        middle = (previous + point) / 2
        if 'nb' in names:
            axis = names.index('nb')
            middle[axis] = round(middle[axis])
        if np.array_equal(middle, previous) or np.array_equal(middle, point):
            return result, kind, factor
        if log is not None:
            print("Backtracking via", middle, "to", point, file=log)
        intermediate, _, _ = advance(middle, history, remaining - 1)
        if not intermediate.success:
            if result.success:
                result = replace(result, status="ambiguous branch")
            return result, 'failed', factor
        retry, _, _ = advance(point, history[-2:] + [(middle, intermediate)], remaining - 1)
        if result.success and retry.success:
            if log is not None:
                print("Coarse and refined candidates:", result.frequency, retry.frequency, file=log)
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
        result, kind, factor = advance(point, history, depth)
        if not result.success:
            failure, failed_point = result.status, tuple(point)
            if log is not None:
                print("Error: Lost root at", point, failure, file=log)
            break
        overlaps.append(_overlap(result, history[-1][1]) if history else np.nan)
        if i % width == 0:
            previous_row_start = point, result
            history = []
        # Predictor history always uses internal units, including beta scans.
        history = history[-2:] + [(point, result)]
        roots.append(replace(result, frequency=result.frequency*factor,
                             normalization=plasma.normalization))
        tracking.append(kind)
        if log is not None:
            print("Accepted:", roots[-1].frequency, "in output units,", kind,
                  "overlap:", overlaps[-1], "ratios valid:", result.ratios_valid, file=log)
    return ScanResult(names, points[:len(roots)], tuple(roots), tuple(tracking),
                      np.asarray(overlaps), plasma.normalization, len(points),
                      failure, failed_point)


def prepare_scan(params, scan1, scan2, scan_type, normalization):
    var, nx, bounds, log, values = scan1
    var2, ny, bounds2, log2, values2 = scan2
    x, y = setup_xarray(values, values2, bounds, bounds2, log, log2, nx, ny, scan_type)
    # Legacy input files may contain placeholders for the scanned variables.
    p = list(params)
    for name, axis in zip((var, var2), (x, y)):
        if axis is None:
            continue
        if name not in PARAMETER:
            raise ValueError("Unknown scan variable: " + name)
        p[PARAMETER[name]] = round(axis[0]) if name == 'nb' else axis[0]
    plasma = dr.from_parameters(p, normalization)
    names, points, _ = scan_grid(plasma, var, x, None if y is None else (var2, y), y is not None)
    return plasma, (names, points, nx)


def HYDROS(params, start, scan1, scan2, log=1, method='default',
           scan_options=(1., 1000., 1.), outfilename='output.log',
           scanfilename='scan.log', scan_type='1d', normalization=1):
    """Legacy file interface. Return the completed prefix only on failure."""
    if scan_type == 'DR-map':
        _, factor = dr.internal_parameters(params, normalization)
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
