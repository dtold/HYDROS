"""Small end-to-end runs using the public input and output formats."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]


def scan(tmp_path, *, expect_success=True, **settings):
    options = dict(nb=64, beta=1., start=[1., -1e-5], nval=3, log=0,
                   scan_range=(.05, .1), theta=60., normalization=2)
    options.update(settings)
    lines = []
    for line in (ROOT / '1dscan').read_text().splitlines():
        key = line.partition('=')[0].strip()
        lines.append(f'{key}= {options[key]!r}' if key in options else line)
    (tmp_path / 'input').write_text('\n'.join(lines))
    return run_driver(tmp_path, 'input', expect_success)


def run_driver(tmp_path, input_file, expect_success=True):
    run = subprocess.run([sys.executable, '-B', ROOT / 'hydros.py', input_file, '--overwrite'],
                         cwd=tmp_path, capture_output=True, text=True, timeout=30)
    log = tmp_path / 'output/output.log'
    assert (run.returncode == 0) == expect_success, run.stderr or run.stdout
    if not expect_success:
        assert 'Lost root' in log.read_text()
    data = np.loadtxt(tmp_path / 'output/1dscan.log', ndmin=2)
    assert data.shape[1] == 8 and np.isfinite(data).all()
    return data


def test_shipped_alfven_scan(tmp_path):
    data = run_driver(tmp_path, ROOT / '1dscan')
    assert len(data) == 400
    # The historical log retried from another branch at the last two points.
    # These are the roots obtained by continuing with half the grid spacing.
    np.testing.assert_allclose(data[[0, -2, -1], 2:4],
                               [[2.23613883, -8.06627028e-7],
                                [.572958368, -3.38404641],
                                [.562555560, -3.42486556]], rtol=2e-7, atol=1e-10)


def test_rectangular_scan_matches_separate_rows(tmp_path):
    grid = scan(tmp_path, scan_type='2d', scanvar2='theta', scan_range2=(60., 70.),
                log2=0, nval2=2)
    np.testing.assert_allclose(grid[:, :2], [[k, a] for a in (60, 70) for k in (.05, .075, .1)])
    for row, theta in zip(grid.reshape(2, 3, 8), (60., 70.)):
        single = scan(tmp_path, theta=theta)
        np.testing.assert_allclose(row[:, 2:], single[:, 2:], rtol=2e-7, atol=1e-10)


def test_fixed_k_angle_scan_in_both_normalizations(tmp_path):
    # The first scanned angle, not the unused nominal angle, sets the initial units.
    args = dict(beta=.25, scanvar='theta', theta=85., scan_range=(60., 62.))
    internal = scan(tmp_path, k=.05, start=[2., 0.], **args)
    external = scan(tmp_path, k=.1, normalization=1, start=[.05, 0.], **args)
    internal[:, 2:4] *= .05 * np.cos(np.deg2rad(internal[:, :1]))
    np.testing.assert_allclose(external, internal, rtol=2e-7, atol=1e-10)


def test_rectangular_lists_in_component_mode(tmp_path):
    grid = scan(tmp_path, scan_type='2d', wavevector_mode=1, scanvar='kperp',
                scan_list1=[.05, .06, .07], scanvar2='kpar', nval2=2,
                scan_list2=[.02, .03])
    np.testing.assert_allclose(grid[:, :2], [[x, y] for y in (.02, .03)
                                             for x in (.05, .06, .07)])


@pytest.mark.parametrize('method', ['default', 'predict'])
def test_backtracking_bridges_a_large_polarization_change(tmp_path, method):
    # At small k, |By/Bz| nearly halves across this step. It fails the
    # 0.2-decade limit in one go but passes over two half steps.
    args = dict(radius=0., dev_limit=.2, method=method)
    partial = scan(tmp_path, nval=2, expect_success=False, **args)
    assert len(partial) == 1
    fine = scan(tmp_path, nval=3, **args)
    recovered = scan(tmp_path, nval=2, **dict(args, method=method + '-bt'))
    np.testing.assert_allclose(recovered, fine[::2], rtol=2e-7, atol=1e-10)
    assert 'backtrack' in (tmp_path / 'output/output.log').read_text().lower()


def test_backtracking_between_rows_keeps_the_requested_grid(tmp_path):
    settings = dict(scan_type='2d', scanvar='theta', scan_range=(60., 62.),
                    scanvar2='k', scan_range2=(.05, .1), log2=0,
                    method='predict-bt', radius=0., dev_limit=.2)
    coarse = scan(tmp_path, nval2=2, **settings)
    fine = scan(tmp_path, nval2=3, **settings)
    np.testing.assert_allclose(coarse, fine.reshape(3, 3, 8)[::2].reshape(6, 8),
                               rtol=2e-7, atol=1e-10)


def test_backtracking_stops_and_keeps_only_completed_points(tmp_path):
    partial = scan(tmp_path, nval=2, method='predict-bt', radius=0.,
                   dev_limit=.01, expect_success=False)
    assert partial.shape == (1, 8)
    assert partial[0, 0] == pytest.approx(.05)


def test_converged_harmonic_scan_can_have_a_stationary_root(tmp_path):
    data = scan(tmp_path, scanvar='nb', scan_range=(64, 128), k=.05)
    np.testing.assert_allclose(data[:, 0], [64, 96, 128])
    np.testing.assert_allclose(data[0, 2:4], data[-1, 2:4], atol=1e-10)


def test_lower_damping_bias_preserves_growth_at_a_repeated_point(tmp_path):
    data = scan(tmp_path, beta=4., Tpar_Tperp=4., start=[0., .35],
                scan_range=(.1, .1), nval=2, method='predict-ldr-bt')
    np.testing.assert_allclose(data[:, 3], .354597895, rtol=2e-7)


@pytest.mark.parametrize("method, end, endpoint", [
    ("predict-bt", 3.6, [4.12139748, -.89190306]),
    ("predict-ldr-bt", 3.6, [4.12139748, -.89190306]),
    ("predict-bt", 3.8, [3.94067382, -.89840016]),
])
def test_midpoint_precedes_distant_root(tmp_path, method, end, endpoint):
    settings = dict(beta=.2, theta=85., start=[4.68269, -1.02278],
                    scan_range=(3., end), method=method)
    coarse = scan(tmp_path, nval=2, **settings)
    fine = scan(tmp_path, nval=9, **settings)
    np.testing.assert_allclose(coarse[-1], fine[-1], rtol=2e-7, atol=1e-10)
    np.testing.assert_allclose(coarse[-1, 2:4], endpoint, atol=2e-7)


def test_split_does_not_silently_change_to_a_different_damped_mode(tmp_path):
    partial = scan(tmp_path, scanvar='beta', scan_range=(4., 2.), nval=31,
                   k=.1, Tpar_Tperp=4., theta=60., start=[0., .35],
                   expect_success=False)
    assert partial[-1, 0] == pytest.approx(8/3)
    assert partial[-1, 3] > 0
