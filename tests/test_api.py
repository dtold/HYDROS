"""The importable API has no dependence on the working directory or last solve."""
from dataclasses import replace
import io

import numpy as np
import pytest

import hydros
from src import dispersion as dr


def test_scalar_inputs_are_copied_before_conversion():
    k = np.array(.1)
    plasma = hydros.Plasma(k=k, theta=60., beta=.25, normalization=1, nb=np.int8(127))
    assert k == .1
    k[...] = .2
    for _ in range(2):
        root = hydros.solve(plasma, .05)
        assert root.success
        assert abs(root.frequency - (.04996093493-2.39503362e-6j)) < 1e-10
    assert k == .2 and plasma.k == .1


@pytest.mark.parametrize("theta", [np.float32(89.9999), np.nextafter(90., 0.)])
def test_small_parallel_component_uses_represented_angle(theta):
    t = float(theta)
    x = .3 * np.sin(np.deg2rad(t))
    p = .3 * np.sin(np.deg2rad(90. - t))
    polar = hydros.Plasma(k=.3, theta=theta, normalization=1, nb=64)
    cartesian = hydros.Plasma(kperp=x, kpar=p, normalization=1, nb=64)
    reference = hydros.solve(cartesian, p)
    point = hydros.solve(polar, p)
    scan = hydros.scan(polar, p, "theta", [theta])
    assert reference.success and point.success and scan.complete
    np.testing.assert_allclose([point.frequency, scan.frequency[0]],
                               reference.frequency, rtol=1e-10, atol=0)


@pytest.mark.parametrize("beta", [np.complex128(1-.1j), np.array([1.]), True])
def test_plasma_requires_real_scalars(beta):
    with pytest.raises(ValueError):
        hydros.Plasma(k=.1, theta=60, beta=beta)


@pytest.mark.parametrize("normalization", [1, 2])
@pytest.mark.parametrize("k, seed, omega_ci, by_over_bx", [
    (.01, 1.581252, .015812526055134142, -1j),
    (.01, 1.581247, .015812465994560630, 1j),
    (.008, 1.581211, .012649689920359067, -1j),
    (.008, 1.581208, .012649665328487224, 1j),
])
def test_close_circular_modes(normalization, k, seed, omega_ci, by_over_bx):
    # Fig. 2 and a longer wavelength. The 80-digit shifted sums resolve
    # opposite polarizations separated by at most 6.01e-8 Omega_ci.
    p = hydros.Plasma(k=k, theta=.0001, Tpar_Tperp=.25, normalization=normalization)
    angle = np.deg2rad(p.theta)
    kpar_rho = p.k * np.cos(angle)
    root = hydros.solve(p, seed * kpar_rho if normalization == 1 else seed)
    assert root.success, root.status
    frequency = root.frequency if normalization == 1 else root.frequency * kpar_rho
    assert abs(frequency - omega_ci) < 1e-11
    # k dot dB = 0, so dBy/dBx = -tan(theta) dBy/dBz.
    assert abs(-np.tan(angle) * root.by_over_bz - by_over_bx) < 1e-4


@pytest.mark.parametrize("normalization", [1, 2])
@pytest.mark.parametrize("seed", [10-6j, 10-8j])
def test_false_roots_in_both_units(normalization, seed):
    # The independent contour check excludes zeros within .02 thermal
    # units of each seed. Convergence to a more distant root is possible.
    p = hydros.Plasma(kperp=.1, kpar=.1, nb=64, normalization=normalization)
    factor = p.kpar if normalization == 1 else 1.
    root = hydros.solve(p, seed * factor)
    assert not root.success or abs(root.frequency / factor - seed) > .02


def test_repeated_direct_calls_ignore_previous_parameters():
    p = [1, .43, .2, 1., 1., 1., 1., 0., 80, 0, 0]
    dr.init(p, io.StringIO())
    dr.init_params(p)
    for x, cap, ratio, w in [(.43, 80, 1., 1.03-.02j), (1.43, 80, 1., 1.02-.02j),
                              (.43, 50, 1., 1.03-.02j), (.43, 80, 2., 1.03-.02j)]:
        value = dr.DR(w, 1., 1., ratio, x, .2, 1., 0., cap, 0, 0)
        state = hydros.Plasma(kperp=x, kpar=.2, Tpar_Tperp=ratio, nb=cap)
        assert value == pytest.approx(np.linalg.det(hydros.matrix(state, w)), abs=1e-13)
        if x == 1.43:
            assert value == pytest.approx(-.19554125591-.00644896685j, abs=1e-10)


def test_unit_polarization_survives_an_undefined_ratio(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    p = hydros.Plasma(k=.1, theta=1e-6, tau=.04, nb=64)
    seed = 3.76175-.00019j
    mode = hydros.solve(p, seed)
    assert mode.success and not mode.ratios_valid
    assert np.isnan(mode.density_over_bz)
    assert np.linalg.norm(mode.polarization) == pytest.approx(1.)
    track = hydros.scan(p, seed, 'k', [.1, .100001])
    assert track.complete and track.overlap[1] > .999
    np.testing.assert_allclose(track.frequency, mode.frequency, atol=1e-10)
    assert not list(tmp_path.iterdir())


def test_omitted_real_resonance_needs_more_harmonics():
    # Even though Gamma_6 is tiny, w*Z near the first omitted pole is large.
    p = hydros.Plasma(kperp=.1, kpar=1e-8, beta=.00027793706139905014, nb=5)
    short = hydros.solve(p, 6e8)
    assert not short.success and short.harmonic_error > 1e-12
    resolved = hydros.solve(replace(p, nb=32), 6e8)
    assert resolved.success and resolved.harmonic_error < 1e-12
    assert abs(resolved.frequency - 6e8) > 1


def test_weak_damping_needs_eighth_harmonic():
    p = hydros.Plasma(kperp=.1, kpar=1e-8, beta=.0001562996648382649, nb=7)
    short = hydros.solve(p, 8e8)
    assert not short.success and short.harmonic_error > 1e-12
    for cap in (8, 32):
        root = hydros.solve(replace(p, nb=cap), 8e8)
        assert root.success
        # Compare the rate itself, not just the complex frequency.
        assert root.frequency.imag == pytest.approx(-.000209274612, rel=1e-3)


def test_named_scan_and_point_frequency_units():
    p = hydros.Plasma(k=.1, theta=60., beta=.25, normalization=1, nb=64)
    mode = hydros.solve(p, .05)
    track = hydros.scan(p, .05, 'theta', [60., 61., 62.])
    assert mode.success and track.complete
    assert mode.frequency == pytest.approx(.0499609349-2.39503362e-6j, abs=1e-9)
    assert mode.frequency == pytest.approx(track.frequency[0])
    assert mode.normalization == track.normalization == track.roots[0].normalization == 1
    assert np.all(np.isfinite(track.table()))


def test_unresolved_map_cells_are_masked_without_losing_valid_samples():
    p = hydros.Plasma(k=.1, theta=60., beta=.2, nb=64)
    _, magnitude = hydros.dispersion_map(p, [0., 1.], [-19., 0.])
    assert np.isnan(magnitude[0]).all()
    assert np.isfinite(magnitude[1]).all()


@pytest.mark.parametrize("settings, wr, raw, scaled", [
    (dict(kperp=.1), 10., 2.47545021419e55, 3.17325406590e-35),
    (dict(kperp=.0001), 10., 2.50218644210e46, 8.82648777014e-50),
    # Between harmonics, the closest one need not have the largest weight.
    (dict(kperp=.0001), 15.2, 8.52223265290e24, 2.11560569515e-36),
    (dict(kperp=1e-8), 5., 6.11137773888e47, 5.60451069184e-24),
    (dict(kperp=.1, beta=.3, eta=.04, Tpar_Tperp=.7, tau=.8, gam=5/3), 10.,
     7.06116999822e55, 5.49227193067e-35),
])
def test_deep_map_resonance(settings, wr, raw, scaled):
    # Shifted harmonic sums at 120–145 digits. Direct double-precision
    # determinants of the assembled matrix lose the subdominant rows.
    p = hydros.Plasma(kpar=.1, nb=90, **settings)
    for normalize, reference in [(False, raw), (True, scaled)]:
        _, values = hydros.dispersion_map(p, [-wr, wr], [-8.], scaled=normalize)
        np.testing.assert_allclose(values, reference, rtol=1e-8, atol=0)


def test_scaled_map_survives_overflow_of_raw_determinant():
    p = hydros.Plasma(kperp=.1, kpar=.1, nb=90)
    _, raw = hydros.dispersion_map(p, [0.], [-19.])
    _, scaled = hydros.dispersion_map(p, [0.], [-19.], scaled=True)
    assert np.isnan(raw[0, 0])
    assert scaled[0, 0] == pytest.approx(.31465113551524, abs=1e-12)
