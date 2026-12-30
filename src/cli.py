"""Read the legacy key=value format as data and run the same solver as the API."""
import argparse
import ast
from contextlib import ExitStack
from dataclasses import asdict
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import unicodedata

import numpy as np
import scipy

from . import dispersion as dr
from . import scan_tools as scans


TEXT = {'scan_type', 'method', 'scanvar', 'scanvar2', 'logfile', 'resultfile'}
INTEGERS = {'wavevector_mode', 'normalization', 'nb', 'nval', 'nval2', 'log', 'log2'}
PAIRS = {'start', 'scan_range', 'scan_range2'}
LISTS = {'scan_list1', 'scan_list2'}
NUMBERS = {'kperp', 'kpar', 'k', 'theta', 'beta', 'tau', 'Tpar_Tperp',
           'gam', 'eta', 'radius', 'dev_limit', 'cp_limit'}


def _number(value):
    if type(value) not in (int, float) or not np.isfinite(float(value)):
        raise ValueError("expected a finite number")
    return value


def _parse(key, text):
    if key in TEXT:
        value = ast.literal_eval(text) if text.startswith(("'", '"')) else text
        if not isinstance(value, str) or not value.strip():
            raise ValueError("expected a nonempty string")
        return value
    if key not in INTEGERS | PAIRS | LISTS | NUMBERS:
        raise ValueError("unknown key")
    if key == 'gam' and re.fullmatch(r'5\s*/\s*3', text):
        return 5/3
    value = ast.literal_eval(text)
    if key in PAIRS | LISTS:
        if not isinstance(value, (tuple, list)) or (key in PAIRS and len(value) != 2):
            raise ValueError("expected a numeric pair" if key in PAIRS else "expected a numeric list")
        return [_number(v) for v in value]
    _number(value)
    if key in INTEGERS:
        if type(value) is not int:
            raise ValueError("expected an integer")
        if key in ('log', 'log2') and value not in (0, 1):
            raise ValueError("expected 0 or 1")
    return value


def read_input(path):
    settings = {}
    for lineno, line in enumerate(path.read_text().splitlines(), 1):
        line = line.partition('#')[0].strip()
        if not line:
            continue
        key, sep, text = line.partition('=')
        key = key.strip()
        try:
            if not sep or not text.strip():
                raise ValueError("expected key = value")
            if key in settings:
                raise ValueError("duplicate key")
            settings[key] = _parse(key, text.strip())
        except (ValueError, SyntaxError, OverflowError) as exc:
            raise ValueError(f"line {lineno}, {key}: {exc}") from exc
    return settings


def _axis(p, second=False):
    suffix = '2' if second else ''
    values = p.get('scan_list2' if second else 'scan_list1', [])
    bounds = p.get('scan_range'+suffix)
    if not values and bounds is None:
        raise ValueError("missing scan_range"+suffix+" or explicit list")
    if not values and 'nval'+suffix not in p:
        raise ValueError("missing nval"+suffix+" for scan range")
    return (p['scanvar'+suffix], p.get('nval'+suffix, len(values)), bounds,
            p.get('log'+suffix, 0), values)


def _prepare(p):
    mode = p.get('wavevector_mode', 2)
    norm = p.get('normalization', 2)
    params = [mode, p.get('kperp'), p.get('kpar'), p.get('beta', 1.), p.get('tau', 1.),
              p.get('Tpar_Tperp', 1.), p.get('gam', 1.), p.get('eta', 0.), p.get('nb', 2000),
              p.get('theta'), p.get('k')]
    kind = p.get('scan_type', '1d')
    if kind == 'DR-map':
        return dr.from_parameters(params, norm), None
    if kind not in ('1d', '2d'):
        raise ValueError("scan_type must be 1d, 2d or DR-map")
    second = _axis(p, True) if kind == '2d' or p.get('scan_list2') else (None, 0, None, 0, [])
    return scans.prepare_scan(params, _axis(p), second, kind, norm)


def _revision():
    try:
        return subprocess.check_output(
            ['git', '-C', str(Path(__file__).resolve().parents[1]), 'rev-parse', 'HEAD'],
            text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _outputs(args, p, is_map):
    folder = args.output_dir
    name = 'DR2d.log' if is_map else p.get('resultfile', 'scan.log')
    paths = {'results': folder/name, 'log': folder/p.get('logfile', 'output.log'),
             'diagnostics': folder/(name+'.json')}
    if args.plot:
        paths['plot'] = folder/args.plot
        if paths['plot'].suffix.lower() not in ('.png', '.svg', '.pdf'):
            raise ValueError("choose a .png, .svg or .pdf plot filename")
    # Resolve before creation as well as checking existing hard links.
    # Default macOS filesystems ignore case and Unicode composition.
    def key(path):
        resolved = path.resolve()
        if sys.platform == 'darwin':
            return Path(unicodedata.normalize('NFD', str(resolved).casefold()))
        return resolved

    seen = [args.input]
    for path in paths.values():
        if folder.resolve() not in path.resolve().parents:
            raise ValueError(f"output must be inside --output-dir: {path}")
        if any(key(path) == key(old) or key(path) in key(old).parents or
               key(old) in key(path).parents or
               (path.exists() and old.exists() and path.samefile(old)) for old in seen):
            raise ValueError(f"input and output paths must be distinct: {path}")
        if any(parent.exists() and not parent.is_dir() for parent in path.parents):
            raise ValueError(f"output parent must be a directory: {path}")
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError(f"not a regular output file: {path}")
        seen.append(path)
    return paths


def _open_outputs(stack, paths, args):
    # Never truncate an earlier result while a later destination might
    # still fail to open or alias it on the actual filesystem.
    mode = 'a' if args.overwrite else 'x'
    seen = [args.input.stat()]
    files = {}
    for label, path in paths.items():
        stream = stack.enter_context(path.open(mode + ('b' if label == 'plot' else '')))
        info = os.fstat(stream.fileno())
        if any(os.path.samestat(info, old) for old in seen):
            raise ValueError(f"input and output paths must be distinct: {path}")
        seen.append(info)
        files[label] = stream
    if args.overwrite:
        for stream in files.values():
            stream.seek(0)
            stream.truncate()
    return files


def _map_axis(bounds, count):
    if count < 2 or not np.all(np.isfinite(bounds)) or bounds[0] >= bounds[1]:
        raise ValueError("map needs increasing finite bounds and at least two points per axis")
    with np.errstate(over='ignore', invalid='ignore'):
        values = np.linspace(*bounds, count)
    if not np.all(np.isfinite(values)) or not np.all(values[1:] > values[:-1]):
        raise ValueError("map needs distinct finite samples; widen bounds or reduce --shape")
    return values


def _pair(value):
    return [float(value.real), float(value.imag)] if np.isfinite(value) else None


def _diagnostics(result):
    rows = []
    for point, root, method, overlap in zip(result.points, result.roots, result.tracking, result.overlap):
        rows.append(dict(point=point.tolist(), frequency=_pair(root.frequency),
                         by_over_bz=_pair(root.by_over_bz), density_over_bz=_pair(root.density_over_bz),
                         polarization=[_pair(v) for v in root.polarization],
                         ratios_valid=root.ratios_valid, residual=_pair(root.residual),
                         smallest_singular_value=float(root.singular_value),
                         harmonics_used=int(root.harmonics_used), harmonic_error=float(root.harmonic_error),
                         overlap=float(overlap) if np.isfinite(overlap) else None,
                         status=root.status, tracking=method, polished=root.polished))
    return dict(variables=result.variables, requested=result.requested, complete=result.complete,
                failure=result.failure, failed_point=result.failed_point, rows=rows)


def _run(args):
    p = read_input(args.input)
    plasma, grid = _prepare(p)
    is_map = grid is None
    paths = _outputs(args, p, is_map)
    norm = plasma.normalization
    ku, wu = ('k d_i', 'Omega_ci') if norm == 1 else ('k rho_i_parallel', 'k_parallel v_ti_parallel')
    first, factor = plasma.internal()
    print(f"Normalization {norm}: {ku}; frequency and signed growth in {wu}")
    active = {key: value for key, value in asdict(plasma).items() if value is not None}
    print("First state:", ", ".join(f"{key}={value:g}" for key, value in active.items()
                                   if key != 'normalization'))
    x, z = dr.wavevector(first)
    print(f"Internal (kperp, kpar) rho_i_parallel: ({x:.10g}, {z:.10g})")
    meta = dict(input=p, first_state=asdict(plasma), k_units=ku, frequency_unit=wu,
                eta_unit='rho_i_parallel^2 Omega_ci', revision=_revision(),
                numpy=np.__version__, scipy=scipy.__version__)
    if is_map:
        nx, ny = args.shape or (101, 101)
        xr, yr = args.real or (0., 3.*factor), args.imag or (-3.*factor, 0.)
        real, imag = _map_axis(xr, nx), _map_axis(yr, ny)
        print(f"Map: {nx} x {ny}, real={xr}, imaginary={yr}, scaled={args.scaled}")
        meta.update(shape=[nx, ny], real=xr, imag=yr, scaled=args.scaled)
    else:
        if args.shape or args.real or args.imag or args.scaled:
            raise ValueError("map options require scan_type=DR-map")
        names, points, width = grid
        start = complex(*p['start'])
        method = p.get('method', 'predict')
        options = (p.get('radius', 1.), p.get('dev_limit', .5), p.get('cp_limit', .3))
        scans.validate_tracking(start, method, options)
        print(f"{len(points)} requested points; method={method}")
        for suffix, key in [('', 'scan_list1'), ('2', 'scan_list2')]:
            if p.get(key):
                count = width if not suffix or p.get('scan_type') != '2d' else len(points)//width
                print(f"{key}: {len(p[key])} supplied -> {count} points; overrides scan_range{suffix}")
        for key, column in zip(names, points.T):
            print(f"{key}: {column[0]:g} -> {column[-1]:g}, min={min(column):g}, max={max(column):g}")
            if key in p:
                print(f"  Nominal {key}={p[key]} overridden by scan.")
        print(f"Seed: {start}; internal: {start/factor}; isotropic long-wave Alfven estimate (internal): "
              f"{1/np.sqrt(plasma.beta):.8g}")
        meta.update(width=width, method=method, tracking_options=options)
    for label, path in paths.items():
        print(f"{label}: {path}" + (" (exists)" if path.exists() else ""))
    if args.check:
        return 0
    if not args.overwrite and any(path.exists() for path in paths.values()):
        raise ValueError("output exists; choose --output-dir or use --overwrite")
    if args.plot:
        import matplotlib
        matplotlib.use('Agg')
        from . import plotting
    for path in paths.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        files = _open_outputs(stack, paths, args)
        log = files['log']
        print("Solver candidates in internal k_parallel v_ti_parallel units", file=log)
        if is_map:
            w, data = dr.dispersion_map(plasma, real, imag, scaled=args.scaled, log=log)
            scans.write_2d_scan(files['results'], w.real, w.imag, data, norm, args.scaled)
            masked = int(np.count_nonzero(~np.isfinite(data)))
            print(f"Map: {masked} unresolved cells of {data.size}", file=log)
            print(f"Map: {masked} unresolved cells of {data.size}")
            meta.update(masked=masked, complete=masked == 0)
        else:
            result = scans.track(plasma, start, grid, method, options, log)
            scans.write_scan(files['results'], result)
            meta.update(_diagnostics(result))
            recovered = [i for i, method in enumerate(result.tracking, 1) if method != 'primary']
            invalid = [i for i, r in enumerate(result.roots, 1) if not r.ratios_valid]
            polished = [i for i, r in enumerate(result.roots, 1) if r.polished]
            print(f"Accepted {len(result.roots)}/{result.requested}")
            for label, rows in (('recovered', recovered), ('polished', polished),
                                ('undefined field ratios', invalid)):
                if rows:
                    print(f"  {label}: {len(rows)}, first at row {rows[0]}")
            if not result.complete:
                last = result.frequency[-1] if result.roots else "none"
                location = ", ".join(f"{key}={v:g}" for key, v in zip(names, result.failed_point))
                print(f"Incomplete scan at {location}: {result.failure}; "
                      f"last accepted frequency: {last}", file=sys.stderr)
        json.dump(meta, files['diagnostics'], indent=2, allow_nan=False)
        if args.plot:
            fig = (plotting.plot_map(w, data, norm, args.scaled) if is_map
                   else plotting.plot_scan(result))
            fig.savefig(files['plot'], format=paths['plot'].suffix[1:].lower(), dpi=160)
    return 0 if meta['complete'] else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description="HYDROS hybrid-kinetic dispersion solver")
    parser.add_argument("input", type=Path, nargs="?", default=Path("parameters"),
                        help="key=value input (default: parameters)")
    parser.add_argument("--check", action="store_true", help="validate and show the resolved run without writing")
    parser.add_argument("--output-dir", type=Path, default=Path("output"))
    parser.add_argument("--overwrite", action="store_true", help="replace existing outputs")
    parser.add_argument("--plot", metavar="FILE", help="save a diagnostic plot under the output directory")
    parser.add_argument("--shape", nargs=2, type=int, metavar=("NX", "NY"), help="map dimensions")
    parser.add_argument("--real", nargs=2, type=float, metavar=("MIN", "MAX"), help="map real-frequency bounds")
    parser.add_argument("--imag", nargs=2, type=float, metavar=("MIN", "MAX"), help="map signed growth bounds")
    parser.add_argument("--scaled", action="store_true", help="map the row-scaled instead of raw determinant")
    args = parser.parse_args(argv)
    try:
        return _run(args)
    except KeyError as exc:
        parser.error(f"{args.input}: missing required key {exc}")
    except (OSError, ValueError, ImportError, OverflowError) as exc:
        parser.error(f"{args.input}: {exc}")
