"""Parameter grids and continuation of a single HYDROS mode."""
import numpy as np
from numpy.polynomial.polynomial import polyfit, polyval
from scipy.interpolate import InterpolatedUnivariateSpline

from dispersion import DR_Solve, DR_point, PlotDR2d, init, wavevector


PARAMETER = {'kperp': 1, 'kpar': 2, 'beta': 3, 'tau': 4, 'Tpar_Tperp': 5,
             'eta': 7, 'nb': 8, 'theta': 9, 'k': 10}
WAVENUMBERS = ('k', 'kpar', 'kperp')


def _axis(values, bounds, logarithmic, count):
    if count < 1:
        raise ValueError("A scan needs at least one point")
    if len(values):
        if len(values) == count:
            return np.asarray(values, dtype=float)
        if len(values) == 1:
            return np.full(count, values[0], dtype=float)
        # Keep the original cubic interpolation for longer prescribed lists.
        spline = InterpolatedUnivariateSpline(range(len(values)), values,
                                             k=min(3, len(values) - 1))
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
    spline = InterpolatedUnivariateSpline(scan_list, scan_list2,
                                         k=min(3, len(scan_list) - 1))
    return x, spline(x)


def _predict(history, target, method):
    """Extrapolate only along the current row, from at most three points."""
    previous = history[-1][1]
    guess = np.array(previous[:2])
    if method.startswith('predict') and len(history) > 1:
        x = [point[0] for point, result in history]
        if len(set(x)) == len(x):
            values = [result[:2] for point, result in history]
            guess = polyval(target[0], polyfit(x, values, len(x) - 1))
    if 'ldr' in method:
        guess[1] = -0.75 * abs(guess[1])
    return guess


def _log_change(a, b):
    if a == b:
        return 0.
    if a == 0 or b == 0:
        return np.inf
    return abs(np.log10(abs(a)) - np.log10(abs(b)))


def _continuous(result, history, dev_limit, cp_limit):
    previous = history[-1][1]
    # A resolved root can be stationary, e.g. as the harmonic cap rises.
    # DR_Solve has checked both the determinant and polarization at this point.
    omega = result[0]

    # As in the original entropy-mode check, allow a vanishing real
    # frequency when it was already small or was dropping rapidly.
    if abs(omega) < 1e-3:
        if abs(previous[0]) < 1e-3:
            return True
        if len(history) > 1:
            x0, x1 = history[-2][0][0], history[-1][0][0]
            old = abs(history[-2][1][0])
            if old and x0 > 0 and x1 > 0 and x0 != x1:
                if np.log(abs(previous[0]) / old) / np.log(x1 / x0) < -2:
                    return True
    elif _log_change(omega, previous[0]) > dev_limit:
        return False

    for a, b in zip(result[2:4], previous[2:4]):
        if _log_change(a, b) > dev_limit:
            return False
        # A phase just below -pi is close to one just above +pi.
        if abs(np.angle(a * b.conjugate())) >= cp_limit * 2 * np.pi:
            return False
    return True


def _solve_step(params, guess, history, options, logfile):
    radius, dev_limit, cp_limit = options

    def attempt(start):
        print("start =", start, file=logfile)
        wr, wi, by, dn, success, _ = DR_Solve(params, start)
        if not success:
            return None
        result = wr, wi, by, dn
        if not history or _continuous(result, history, dev_limit, cp_limit):
            return result
        print("Rejected discontinuous root:", wr, wi, file=logfile)
        return None

    result = attempt(guess)
    if result is not None or not history or not radius:
        return result

    # Probe eight directions, then solve only from the best on each ring.
    angles = np.arange(-4, 4) * np.pi / 4
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    for fraction in (0.1, 0.2, 0.5, 1.):
        trials = guess + fraction * radius * np.linalg.norm(guess) * directions
        scores = [DR_point(params, trial, normalized=True) for trial in trials]
        best = np.argmin(scores)
        if np.isfinite(scores[best]):
            result = attempt(trials[best])
            if result is not None:
                return result
    return None


def HYDROS(params, start, scan1, scan2, log=1, method='default',
           scan_options=(1., 1000., 1.), outfilename='output.log',
           scanfilename='scan.log', scan_type='1d', normalization=1):
    """Write requested points, returning the completed prefix only on failure."""
    print('THIS IS HYDROS v1.0.0')
    if scan_type == 'DR-map':
        w, values = PlotDR2d(params, np=(800, 800), cntr=[1.5, -1.5],
                             raxis=3., iaxis=3., outfilename=outfilename)
        write_2d_scan('DR2d.log', w.real, w.imag, values)
        return

    var, nx, bounds, log, values = scan1
    var2, ny, bounds2, log2, values2 = scan2
    x, y = setup_xarray(values, values2, bounds, bounds2, log, log2, nx, ny, scan_type)
    variables = [var] if y is None else [var, var2]
    if len(set(variables)) != len(variables):
        raise ValueError("The scan variables must be distinct")
    if params[0] not in (1, 2) or normalization not in (1, 2):
        raise ValueError("wavevector_mode and normalization must be 1 or 2")
    incompatible = ('k', 'theta') if params[0] == 1 else ('kperp', 'kpar')
    for name in variables:
        if name not in PARAMETER or name in incompatible:
            raise ValueError("Invalid scan variable for this wavevector_mode: " + name)
    if normalization == 1 and 'beta' in variables:
        raise ValueError("d_i normalization is not supported for beta scans")

    # Work in internal units throughout continuation. Use the actual first
    # grid point for the seed, including both axes and any explicit lists.
    base = list(params)
    length_scale = np.sqrt(base[3]) if normalization == 1 else 1.
    for name in WAVENUMBERS:
        base[PARAMETER[name]] *= length_scale
    scale = np.array([length_scale if name in WAVENUMBERS else 1.
                      for name in variables])
    points = np.column_stack([x] if y is None else [x, y]) * scale

    def parameters(point):
        p = base.copy()
        for name, value in zip(variables, point):
            if name == 'nb':
                if value < 1 or not np.isclose(value, round(value), rtol=0):
                    raise ValueError("nb must be a positive integer")
                value = round(value)
            p[PARAMETER[name]] = value
        return p

    def frequency_scale(p):
        if normalization == 2:
            return 1.
        kperp, kpar = wavevector(p)
        if kpar <= 0 or kperp <= 0:
            raise ValueError("d_i normalization needs positive kpar and kperp")
        return kpar

    initial = np.asarray(start, dtype=float) / frequency_scale(parameters(points[0]))
    depth = 3 if method.endswith('-bt') else 0
    if depth:
        method = method[:-3]
    if method not in ('default', 'predict', 'ldr', 'default-ldr', 'predict-ldr'):
        raise ValueError("Unknown tracking method: " + method)

    def advance(point, history, remaining):
        guess = _predict(history, point, method) if history else initial
        result = _solve_step(parameters(point), guess, history, scan_options, logfile)
        if result is not None or not history or not remaining:
            return result

        # Temporary midpoints must not alter the requested output grid, row
        # offsets or predictor history if a retry fails.
        previous = history[-1][0]
        middle = (previous + point) / 2
        if 'nb' in variables:
            axis = variables.index('nb')
            middle[axis] = round(middle[axis])
        if np.array_equal(middle, previous) or np.array_equal(middle, point):
            return None
        print("Backtracking via", middle, "to", point, file=logfile)
        intermediate = advance(middle, history, remaining - 1)
        if intermediate is None:
            return None
        return advance(point, history[-2:] + [(middle, intermediate)], remaining - 1)

    omega = np.zeros(len(x))
    gamma = np.zeros(len(x))
    by = np.zeros(len(x), dtype=complex)
    dn = np.zeros(len(x), dtype=complex)
    history = []
    with open(outfilename, 'w') as logfile, init_resultfile(scanfilename) as scanfile:
        init(base, logfile)
        for i, point in enumerate(points):
            print('\r Computing index %d/%d.' % (i + 1, len(x)), end='', flush=True)
            print("\nComputing index no.", i + 1, dict(zip(variables, point)), file=logfile)
            row_start = i % nx == 0
            if row_start and i:
                # Take the vertical step from the first point of the previous
                # row. Never extrapolate across the wrap in the fast axis.
                history = [previous_row_start]
            result = advance(point, history, depth)
            if result is None:
                print('\nLost root on index %d/%d, aborting scan.' % (i + 1, len(x)))
                print("Error: Lost root at", point, file=logfile)
                return (points[:i, 0], omega[:i], gamma[:i], by[:i], dn[:i],
                        points[:i, 1] if y is not None else None)

            omega[i], gamma[i], by[i], dn[i] = result
            if row_start:
                previous_row_start = point, result
                history = []
            history = history[-2:] + [(point, result)]
            factor = frequency_scale(parameters(point))
            write_result_to_scanfile(scanfile, x[i], 0. if y is None else y[i],
                                     omega[i] * factor, gamma[i] * factor, by[i], dn[i])
    print("\nScan complete.")


def init_resultfile(resultfilepath):
    file = open(resultfilepath, 'w')
    file.write('#%15s %16s %16s %16s %16s %16s %16s %16s\n' %
               ('var1', 'var2', 'omega', '-gamma', 'Re(dBy/dBz)', 'Im(dBy/dBz)',
                'Re(dn/dBz)', 'Im(dn/dBz)'))
    return file


def write_result_to_scanfile(file, a, b, c, d, e, f):
    file.write('%16.8e %16.8e %16.8e %16.8e %16.8e %16.8e %16.8e %16.8e\n' %
               (a, b, c, d, e.real, e.imag, f.real, f.imag))


def write_2d_scan(file, w, g, DR):
    with open(file, 'w') as output:
        output.write('#%15s %16s %16s\n' % ('omega', 'gamma', 'DR'))
        for values in zip(w.flat, g.flat, DR.flat):
            output.write('%16.8e %16.8e %16.8e\n' % values)
