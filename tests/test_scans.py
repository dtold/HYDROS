"""End-to-end scans through the Python API and command line."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import hydros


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


@pytest.mark.filterwarnings("error:.*poorly conditioned.*")
def test_tightly_spaced_angle_predictor():
    angles = 89.999 + 1e-6 * np.arange(5)
    plasma = hydros.Plasma(k=.01, theta=angles[0], nb=64)
    track = hydros.scan(plasma, 1., 'theta', angles)
    assert track.complete
    reverse = hydros.scan(plasma, track.frequency[-1], 'theta', angles[::-1])
    assert reverse.complete
    np.testing.assert_allclose(track.frequency, reverse.frequency[::-1], atol=1e-11, rtol=0)


def test_prediction_across_extremely_uneven_spacing():
    plasma = hydros.Plasma(k=.1, theta=60., nb=64)
    track = hydros.scan(plasma, 1., 'eta', [0., 1e-200, 2e-200, .01])
    direct = hydros.scan(plasma, 1., 'eta', [0., .01], method='default')
    assert track.complete and direct.complete
    assert abs(track.frequency[-1] - direct.frequency[-1]) < 1e-11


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
    # Even the finest allowed step exceeds this polarization tolerance.
    partial = scan(tmp_path, nval=2, method='predict-bt', radius=0.,
                   dev_limit=.001, expect_success=False)
    assert partial.shape == (1, 8)
    assert partial[0, 0] == pytest.approx(.05)


@pytest.mark.parametrize("beta, perpendicular, start, end, seed, rate", [
    (10., 25/3, .152011278, .1475, .012j, .00248199935),
    (6., 10., .470526316, .488947368, .002j, -.00107502889),
], ids=["oblique-firehose", "mirror"])
def test_backtracking_near_marginal_stability(beta, perpendicular, start, end, seed, rate):
    # Fig. 7 spacing: the firehose growth rate drops steeply and the
    # mirror branch crosses into damping just beyond the visible panel.
    plasma = hydros.Plasma(k=start, theta=45., beta=beta, tau=beta,
                           Tpar_Tperp=beta/perpendicular, normalization=1, nb=64)
    coarse = hydros.scan(plasma, seed, 'k', [start, end], method='predict-bt')
    fine = hydros.scan(plasma, seed, 'k', np.linspace(start, end, 17), method='predict-bt')
    assert coarse.complete and fine.complete
    assert coarse.frequency[-1] == pytest.approx(1j * rate, abs=1e-10)
    np.testing.assert_allclose(coarse.frequency, fine.frequency[::16], atol=1e-11, rtol=0)


def test_dubart_low_beta_proton_cyclotron_scan():
    # Dubart et al. (2023), Fig. 1b: start at the parallel marginal point.
    A = 10**(12/19)
    theta = .0001
    kc = (A - 1) / np.sqrt(A)
    wc = (A - 1) / A
    kpar = np.linspace(kc, .05*kc, 161)
    k = kpar / np.cos(np.deg2rad(theta))
    plasma = hydros.Plasma(beta=.01, Tpar_Tperp=1/A, k=k[0], theta=theta, normalization=1)
    track = hydros.scan(plasma, wc, 'k', k, method='predict-bt')
    assert track.complete, (track.failure, track.failed_point)
    assert track.frequency[0] == pytest.approx(wc, rel=0, abs=1e-10)
    # The other circular polarization has the opposite sign.
    np.testing.assert_allclose(np.tan(np.deg2rad(theta))*track.by_over_bz, 1j, atol=1e-6)

    # Reference: solve A-1-w-K² + (A*w-A+1)*Z((w-1)/s)/s = 0, s = K*sqrt(beta).
    # Allow half a grid step for the peak location and interpolation error at half height.
    growth = track.frequency.imag
    peak = np.argmax(growth)
    assert kpar[peak] == pytest.approx(1.40834217, abs=(kpar[0] - kpar[1])/2)
    assert growth[peak] == pytest.approx(.00290687439, rel=2e-4)
    upper = np.interp(growth[peak]/2, growth[:peak+1], kpar[:peak+1])
    assert upper == pytest.approx(1.53351738, rel=2e-4)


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


def test_near_parallel_beta_scan_preserves_magnetic_helicity():
    plasma = hydros.Plasma(k=.001, theta=.01, beta=4., Tpar_Tperp=4., tau=4., nb=64)
    seed = .0005625 + .35355j
    coarse = hydros.scan(plasma, seed, 'beta', [4., 4.25, 4.5], method='predict-bt')
    fine = hydros.scan(plasma, seed, 'beta', np.linspace(4., 4.5, 17), method='predict-bt')
    assert coarse.complete, (coarse.failure, coarse.failed_point)
    assert fine.complete, (fine.failure, fine.failed_point)
    # k dot dB = 0. Both circular modes have almost the same growth rate,
    # but their dBy/dBx have opposite imaginary parts.
    by_over_bx = -np.tan(np.deg2rad(plasma.theta)) * coarse.by_over_bz
    np.testing.assert_allclose(by_over_bx, 1j, atol=.01)
    np.testing.assert_allclose(coarse.frequency, fine.frequency[::8], rtol=2e-7, atol=1e-10)


@pytest.mark.parametrize('normalization', [1, 2])
@pytest.mark.parametrize('k_start, k_end, seed, endpoint', [
    (.5, .75, 17.4, .92829120 - .0295936088j),
    (3., 4.5, 2.04 - .046j, 1.25049297 - .47111763j),
], ids=['fast', 'kinetic-alfven'])
def test_coarse_scan_follows_the_refined_branch(normalization, k_start, k_end, seed, endpoint):
    # At beta=1 both wavevector units coincide. Convert the thermal seed
    # and compare the two grids at the endpoint in cyclotron units.
    plasma = hydros.Plasma(k=k_start, theta=85., nb=192, normalization=normalization)
    cosine = np.cos(np.deg2rad(plasma.theta))
    start = seed * k_start * cosine if normalization == 1 else seed
    coarse = hydros.scan(plasma, start, 'k', [k_start, k_end], method='predict-bt')
    fine = hydros.scan(plasma, start, 'k', np.linspace(k_start, k_end, 17), method='predict-bt')
    assert coarse.complete, (coarse.failure, coarse.failed_point)
    assert fine.complete, (fine.failure, fine.failed_point)
    factor = 1. if normalization == 1 else k_end * cosine
    coarse_end = coarse.frequency[-1] * factor
    fine_end = fine.frequency[-1] * factor
    np.testing.assert_allclose(coarse_end, fine_end, rtol=2e-7, atol=1e-10)
    np.testing.assert_allclose(fine_end, endpoint, rtol=2e-7, atol=1e-10)


@pytest.mark.parametrize('k_end', [3., 3.000001], ids=['repeated', 'nearly-repeated'])
def test_lower_damping_option_keeps_the_local_branch(k_end):
    plasma = hydros.Plasma(k=3., theta=85., beta=.2, nb=192)
    seed = 2.4 - 2j
    unbiased = hydros.scan(plasma, seed, 'k', [3., k_end], method='predict-bt')
    biased = hydros.scan(plasma, seed, 'k', [3., k_end], method='predict-ldr-bt')
    assert unbiased.complete, (unbiased.failure, unbiased.failed_point)
    assert biased.complete, (biased.failure, biased.failed_point)
    np.testing.assert_allclose(unbiased.frequency, 2.49488725 - 2.22757821j, atol=1e-6)
    np.testing.assert_allclose(biased.frequency, unbiased.frequency, rtol=2e-7, atol=1e-10)


@pytest.mark.parametrize("count", [3, 76])
def test_generic_scan_stays_on_fifth_bernstein_branch(count):
    plasma = hydros.Plasma(k=5., theta=89.999, normalization=1, nb=64)
    track = hydros.scan(plasma, 5.45, 'k', np.linspace(5., 1.25, count), method='predict-bt')
    assert track.complete, (track.failure, track.failed_point)
    # In cyclotron units this branch approaches the fifth harmonic from above.
    np.testing.assert_array_less(5., track.frequency.real)
    np.testing.assert_array_less(track.frequency.real, 6.)
