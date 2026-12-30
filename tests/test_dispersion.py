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
