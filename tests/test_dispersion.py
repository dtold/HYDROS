import io
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import dispersion


def solve_and_check_polarization(k, theta, beta, guess):
    # Isotropic ions, equal temperatures, isothermal electrons, no resistivity.
    params = [2, 0.0, 0.0, beta, 1.0, 1.0, 1.0, 0.0, 64, theta, k]
    angle = theta * np.pi / 180
    kperp, kpar = k * np.sin(angle), k * np.cos(angle)
    args = (beta, 1.0, 1.0, kperp, kpar, 1.0, 0.0, 64, theta, k)
    dispersion.init(params, io.StringIO())

    wr, wi, by, dn, status, residual = dispersion.DR_Solve(
        params, [guess.real, guess.imag]
    )
    assert status == 1, f"root rejected with residual {residual}"
    omega = complex(wr, wi)
    dispersion.DR(omega, *args)
    matrix = np.asarray(dispersion.mat)
    unit_rows = matrix / np.linalg.norm(matrix, axis=1)[:, None]
    assert abs(residual) <= 1e-10
    assert residual == pytest.approx(np.linalg.det(unit_rows), abs=1e-13)

    # The reported ratios give the vector [dBy, dBz, dn] / dBz. Test its
    # backward error in each row; a large row must not hide another row's error.
    polarization = np.array([by, 1.0, dn], dtype=complex)
    backward_error = np.linalg.norm(unit_rows @ polarization, ord=np.inf)
    assert backward_error / np.linalg.norm(polarization) < 1e-10

    # Direct evaluations still expose the raw determinant for maps and callers.
    raw_at_guess = dispersion.DR(guess, *args)
    assert raw_at_guess == pytest.approx(np.linalg.det(dispersion.mat))
    return omega, by


def test_high_frequency_hall_whistler():
    # FIDEL-EM external_solver_comparison.md: k rho_i = 0.1 and k d_i = 500.
    omega, by = solve_and_check_polarization(0.1, 85.0, 4e-8, 2.5e6 + 0j)
    omega_over_omega_ci = omega * (0.1 * np.cos(np.deg2rad(85.0)))
    assert omega_over_omega_ci == pytest.approx(21794.71533, abs=2e-5)
    assert by == pytest.approx(-1.00356j, abs=5e-6)


@pytest.mark.parametrize(
    "k, theta, guess, reference",
    [
        (0.02, 87.5, 1.0 + 0j, 1.000052889247 - 1.455456608e-5j),
        (1.3, 60.0, 0.8 - 0.6j, 0.781060803516 - 0.605745799074j),
    ],
)
def test_alfven_branch(k, theta, guess, reference):
    # ISSS-16 Macau kaw_reference.csv reports omega/(k_parallel v_A).
    # At beta_i = 1 this is the solver's internal frequency normalization.
    omega, _ = solve_and_check_polarization(k, theta, 1.0, guess)
    assert omega == pytest.approx(reference, abs=2e-9)


@pytest.mark.parametrize("seed", [10-6j, 10-8j])
def test_flat_determinant_is_not_a_zero(seed):
    # At both seeds the scaled determinant can be below 1e-20, but the
    # 90-digit fixed-band determinant has zero winding on a radius-.02 circle.
    p = [1, .1, .1, 1., 1., 1., 1., 0., 64, 0, 0]
    dispersion.init(p, io.StringIO())
    wr, wi, _, _, status, _ = dispersion.DR_Solve(p, [seed.real, seed.imag])
    assert not status or abs(complex(wr, wi) - seed) > .02


def test_unresolved_harmonic_cap_cannot_report_success():
    p = [2, 0., 0., 1., 1., 1., 1., 0., 1, 60., 1.3]
    log = io.StringIO()
    dispersion.init(p, log)
    assert not dispersion.DR_Solve(p, [.78, -.61])[4]
    assert "harmonic" in log.getvalue().lower()


def test_distant_harmonic_is_not_skipped():
    # Fixed-band, 80-digit result. Harmonic 10 matters after a tiny pair at 6.
    p = [1, .1, .1, 1., 1., 1., 1., 0., 64, 0, 0]
    dispersion.init(p, io.StringIO())
    assert dispersion.DR_point(p, [100., -8.], normalized=True) == pytest.approx(
        .004776025626902576, rel=1e-9)


def test_nearly_perpendicular_alfven_root():
    p = [2, 0., 0., .2, 1., 1., 1., 0., 128, 89.999, .01]
    dispersion.init(p, io.StringIO())
    re, im, _, _, status, _ = dispersion.DR_Solve(p, [2.236, 0.])
    assert status
    assert complex(re, im) == pytest.approx(2.23614302084284-7.8632156248e-7j, abs=1e-10)


@pytest.mark.parametrize('angle', [.00001, .000001])
def test_near_parallel_acoustic_frequency_and_polarization(angle):
    p = [2, 0., 0., 1., .04, 1., 1., 0., 64, angle, .1]
    dispersion.init(p, io.StringIO())
    re, im, by, dn, status, _ = dispersion.DR_Solve(p, [3.76175, -.00019])
    assert status
    assert complex(re, im) == pytest.approx(3.76175271188291-.00019483413338j, abs=1e-10)
    # From a density-normalized high-precision solve; only check ratios
    # where the parallel magnetic component is resolved.
    if angle == .00001:
        assert dn == pytest.approx(33546237189668-3751206513.74j, rel=1e-6)
        assert by == pytest.approx(8.4738-356815.175j, rel=1e-6)


def test_unshifted_harmonics_match_independent_velocity_moments():
    # Project the Vlasov source on J_n, J'_n; integrate with 80 Laguerre
    # and 128 shifted Hermite nodes. Both signs of n through 80 included.
    args = (.8, 1.3, 1.25, 1.2, .43, 5/3, .07, 80, 0, 0)
    expected = [
        [.406887399238110+.183279358514652j, .211768308194956+2.03229591493427j,
         .077219566303774+.337361454503271j],
        [.388038453629861+.352213835717316j, -.154233694700695-.102514974299507j,
         -.216564314128703-.136823608832548j],
        [.745002837560737-.634393653545737j, .438569890854252-.100385436194907j,
         -1.81583020735914-.496421390538079j],
    ]
    dispersion.DR(.85+.26j, *args)
    np.testing.assert_allclose(dispersion.mat, expected, rtol=2e-12, atol=2e-12)


def test_nearly_perpendicular_transverse_row():
    # 55-digit fixed-band reference, divided by k_parallel rho_i.
    dispersion.DR(1.2-.05j, 1., 1., 1., 1., 1e-8, 1., 0., 80, 0, 0)
    np.testing.assert_allclose(dispersion.mat[1] / 1e-8, [
        -.085191535092204-.020523597458694j,
        -.613662639282866+.025569276636786j,
        -.425957675461020+.017748236477542j], rtol=1e-11)
