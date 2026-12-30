"""Check physical equivalence and legacy result units through the scan API."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from scan_tools import HYDROS


def plasma(beta, *, mode=1, kperp=0.25, kpar=0.12):
    # Anisotropic ions, adiabatic electrons and nonzero resistivity.
    # eta is normalized by rho_i_parallel**2 * Omega_ci in both modes.
    return [mode, kperp, kpar, beta, 0.7, 0.8, 5 / 3, 0.022, 64, 75.0, 0.4]


def run_scan(tmp_path, name, params, first, second=None, *, normalization=2,
             seed=(2.0, -0.001), scan_type="1d", dev_limit=0.5):
    var, values = first
    axis = [var, len(values), (0.0, 0.0), 0, values]
    var2, values2 = second if second is not None else ("beta", [])
    axis2 = [var2, len(values2), (0.0, 0.0), 0, values2]
    results = tmp_path / f"{name}.dat"
    partial = HYDROS(params, seed, axis, axis2, method="predict",
                     scan_options=(0.0, dev_limit, 0.3),
                     outfilename=tmp_path / f"{name}.log", scanfilename=results,
                     scan_type=scan_type, normalization=normalization)
    return partial, np.loadtxt(results, ndmin=2)


def test_paired_scan_matches_in_both_normalizations_and_wavevector_modes(tmp_path):
    beta = 0.36
    kperp = np.array([0.08, 0.09, 0.10])
    kpar = np.array([0.040, 0.043, 0.049])
    k = np.hypot(kperp, kpar)
    theta = np.rad2deg(np.arctan2(kperp, kpar))
    seed = np.array([1.7, -0.001])
    for mode, first, second in (
        (1, ("kperp", kperp), ("kpar", kpar)),
        (2, ("k", k), ("theta", theta)),
    ):
        for normalization in (2, 1):
            # rho_i_parallel = sqrt(beta_parallel) * d_i and
            # omega/Omega_ci = (kpar*rho_i_parallel) * omega/(kpar*vti_parallel).
            length = np.sqrt(beta) if normalization == 1 else 1.0
            frequency = kpar if normalization == 1 else np.ones_like(kpar)
            x = first[1] / length
            y = second[1] / length if mode == 1 else second[1]
            partial, data = run_scan(
                tmp_path, f"paired-{mode}-{normalization}", plasma(beta, mode=mode),
                (first[0], x), (second[0], y), normalization=normalization,
                seed=seed * frequency[0],
            )
            assert partial is None
            np.testing.assert_allclose(data[:, :2], np.column_stack((x, y)))
            data[:, 2:4] /= frequency[:, None]
            if mode == 1 and normalization == 2:
                reference = data[:, 2:]
            else:
                np.testing.assert_allclose(data[:, 2:], reference, rtol=2e-7, atol=1e-10)


def test_d_i_grid_uses_each_rows_beta_and_each_points_parallel_wavenumber(tmp_path):
    beta_values = [0.36, 0.49]
    kpar_di = [0.075, 0.065]
    kperp_di = 0.15
    # The nominal beta is not the first row's beta.
    first_kpar_rho = kpar_di[0] * np.sqrt(beta_values[0])
    partial, grid = run_scan(
        tmp_path, "reversed-grid", plasma(0.25, kperp=kperp_di),
        ("kpar", kpar_di), ("beta", beta_values), normalization=1, scan_type="2d",
        seed=np.array([1.7, -0.001]) * first_kpar_rho,
    )
    assert partial is None
    coordinates = [(kpar, beta) for beta in beta_values for kpar in kpar_di]
    np.testing.assert_allclose(grid[:, :2], coordinates)
    for i, (kpar, beta) in enumerate(coordinates):
        length = np.sqrt(beta)
        partial, point = run_scan(
            tmp_path, f"standalone-{i}", plasma(beta, kperp=kperp_di * length),
            ("kpar", [kpar * length]), seed=(1.7, -0.001),
        )
        assert partial is None
        point[0, 2:4] *= kpar * length
        np.testing.assert_allclose(grid[i, 2:], point[0, 2:], rtol=2e-7, atol=1e-10)


def test_partial_paired_scan_returns_the_saved_prefix_in_d_i_units(tmp_path):
    # Keep two nearby points, then reject a much larger step with recovery disabled.
    partial, data = run_scan(
        tmp_path, "partial", plasma(0.36), ("kperp", [0.15, 0.155, 0.36]),
        ("kpar", [0.075, 0.081, 0.18]), normalization=1, seed=(0.0765, -0.000045),
        dev_limit=0.05,
    )
    assert partial is not None
    x, omega, gamma, by, dn, y = partial
    assert data.shape == (2, 8)
    np.testing.assert_allclose(data[:, :2], [[0.15, 0.075], [0.155, 0.081]])
    returned = np.column_stack((x, y, omega, gamma, by.real, by.imag, dn.real, dn.imag))
    np.testing.assert_allclose(returned, data, rtol=2e-7, atol=1e-10)
