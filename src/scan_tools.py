"""Parameter grids and continuation of a single HYDROS mode."""
import numpy as np
from numpy.polynomial.polynomial import polyfit, polyval
from scipy.interpolate import PchipInterpolator

from dispersion import DR_Solve, DR_point, PlotDR2d, init, internal_parameters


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


def _predict(history, target, method):
    """Extrapolate only along the current row, from at most three points."""
    previous = history[-1][1]
    guess = np.array(previous[:2])
    if method.startswith('predict') and len(history) > 1:
        x = [point[0] for point, result in history]
        if len(set(x)) == len(x):
            values = [result[:2] for point, result in history]
            guess = polyval(target[0], polyfit(x, values, len(x) - 1))
    if 'ldr' in method and guess[1] < 0:
        guess[1] *= .75
    return guess


def _log_change(a, b):
    if a == b:
        return 0.
    if a == 0 or b == 0:
        return np.inf
    return abs(np.log10(abs(a)) - np.log10(abs(b)))


def _polarization(result):
    v = np.array([result[2], 1., result[3]])
    return v / np.linalg.norm(v)


def _continuous(result, history, dev_limit, cp_limit):
    previous = history[-1][1]
    w, old = complex(*result[:2]), complex(*previous[:2])
    # Guard large changes in the complex frequency, including when both
    # real parts vanish. Allow small absolute changes through marginality.
    if abs(w - old) > max(1e-3, .75 * max(abs(w), abs(old))):
        return False
    if _log_change(max(abs(w), 1e-3), max(abs(old), 1e-3)) > dev_limit:
        return False
    overlap = abs(np.vdot(_polarization(result), _polarization(previous)))
    if overlap < .5:
        return False
    # Pure growth/decay branches can cross Bz=0. Require close agreement
    # of the full vectors rather than testing ratios through that pole.
    if max(abs(w.real), abs(old.real)) < 1e-3:
        return overlap >= .99

    for a, b in zip(result[2:4], previous[2:4]):
        if _log_change(a, b) > dev_limit:
            return False
        # A phase just below -pi is close to one just above +pi.
        if abs(np.angle(a * b.conjugate())) >= cp_limit * 2 * np.pi:
            return False
    return True


def _solve_step(params, guess, history, options, logfile, allow_rings):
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
    if result is None and history and not np.array_equal(guess, history[-1][1][:2]):
        result = attempt(history[-1][1][:2])
    if result is not None or not history or not radius or not allow_rings:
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
                             raxis=3., iaxis=3., outfilename=outfilename,
                             normalization=normalization)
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
    # Keep axes in user units; beta and k_parallel can both vary at each point.
    points = np.column_stack([x] if y is None else [x, y])

    def parameters(point):
        p = list(params)
        for name, value in zip(variables, point):
            if name == 'nb':
                if not np.isfinite(value) or not np.isclose(value, round(value), rtol=0):
                    raise ValueError("nb must be a positive integer")
                value = round(value)
            p[PARAMETER[name]] = value
        return internal_parameters(p, normalization)

    # Reject an invalid scan before truncating files or computing a partial result.
    factors = [parameters(point)[1] for point in points]
    initial = np.asarray(start, dtype=float) / factors[0]
    depth = 3 if method.endswith('-bt') else 0
    if depth:
        method = method[:-3]
    if method not in ('default', 'predict', 'ldr', 'default-ldr', 'predict-ldr'):
        raise ValueError("Unknown tracking method: " + method)

    def advance(point, history, remaining):
        guess = _predict(history, point, method) if history else initial
        result = _solve_step(parameters(point)[0], guess, history, scan_options, logfile,
                             allow_rings=not remaining)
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
        init(params, logfile)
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
                print("Error: Lost root at", point, "(unresolved or ambiguous branch)", file=logfile)
                return (points[:i, 0], omega[:i], gamma[:i], by[:i], dn[:i],
                        points[:i, 1] if y is not None else None)

            omega[i], gamma[i], by[i], dn[i] = result
            omega[i] *= factors[i]
            gamma[i] *= factors[i]
            if row_start:
                previous_row_start = point, result
                history = []
            history = history[-2:] + [(point, result)]
            write_result_to_scanfile(scanfile, x[i], 0. if y is None else y[i],
                                     omega[i], gamma[i], by[i], dn[i])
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
