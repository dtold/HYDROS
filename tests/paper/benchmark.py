"""Optional, offline: python3 -m pytest -q tests/paper/benchmark.py

Told et al. (2016), section 4.2. See README.md for the marker extraction,
sign convention, limiting angles and inferred Fig. 7a anisotropy.
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
import pytest

import hydros


MARKERS = defaultdict(list)
with Path(__file__).with_name("markers.csv").open() as source:
    for row in csv.DictReader(source):
        MARKERS[row["branch"]].append((row["panel"], row["component"],
                                       float(row["kdi"]), float(row["value"])))

# beta_i_parallel, beta_i_perp, beta_e, angle (degrees), initial thermal
# frequency and extra continuation points in k d_i. No per-marker guesses.
CASES = {
    "pfh":   (4, 1, 1, .0001, .011+.354j, np.linspace(.01, 2, 161)),
    "ic":    (1, 4, 1, .0001, (.75-.05j)/1.6, np.linspace(1.6, .01, 161)),
    "lc":    (1e-6, 1e-6, 1e-6, .0001, 995., np.linspace(.01, 5, 161)),
    "l01":   (.01, .01, .01, .0001, 9.95, np.linspace(.01, 5, 161)),
    "l1":    (1, 1, 1, .0001, .9925, np.linspace(.01, 5, 161)),
    "r":     (1, 1, 1, .0001, 1.0075, np.linspace(.01, 5, 161)),
    "sound": (1, 1, 25, .01, 3.76-.0002j, np.geomspace(.001, 1, 161)),
    "ofh":   (10, 25/3, 1, 45, .008j, np.linspace(.1475, .255770677, 161)),
    "mirror": (6, 10, 1, 45, .1j, np.linspace(.01, .470526316, 161)),
    "kaw":   (1, 1, 1, 85, 1-.0001j, np.geomspace(.1, 20, 161)),
    "fast":  (1, 1, 1, 85, 18.1, np.linspace(.01, 3, 161)),
    "slow":  (1, 1, 1, 85, 1.85-1.46j, np.geomspace(.01, 10, 161)),
}


def test_reference_coverage():
    assert set(MARKERS) == set(CASES) | {f"b{i}" for i in range(1, 6)}
    assert sum(map(len, MARKERS.values())) == 621
    assert {m[0] for rows in MARKERS.values() for m in rows} == {
        f"{i}{side}" for i in range(1, 11) for side in "ab"}


def check_curves(branch, kdi, first, second):
    # Compare complex roots after conversion, including intermediate steps.
    np.testing.assert_allclose(first, second, rtol=1e-10, atol=1e-12)
    for norm, frequencies in enumerate((first, second), 1):
        by_k = dict(zip(kdi, frequencies))
        for panel, component, k, reference in MARKERS[branch]:
            value = {"omega": by_k[k].real, "gamma": by_k[k].imag}[component]
            # Rounded coordinates from the PDF. Test weak rates separately
            # from the real part, which can be many orders of magnitude larger.
            assert value == pytest.approx(reference, rel=3e-7, abs=1e-10), (
                f"Fig. {panel}, normalization {norm}, k d_i={k}, {component}")


@pytest.mark.parametrize("branch", CASES)
def test_dispersion_curve(branch):
    beta, perp, electron, theta, seed, grid = CASES[branch]
    kdi = np.unique(np.r_[grid, [m[2] for m in MARKERS[branch]]])
    if grid[0] > grid[-1]:  # approach the nearly degenerate ion modes from large k
        kdi = kdi[::-1]
    krho = kdi * np.sqrt(beta)
    kpar_rho = krho * np.cos(np.deg2rad(theta))
    curves = []
    for norm, k, start in [(1, kdi, seed * kpar_rho[0]), (2, krho, seed)]:
        plasma = hydros.Plasma(k=k[0], theta=theta, beta=beta, tau=beta/electron,
                               Tpar_Tperp=beta/perp, nb=192, normalization=norm)
        track = hydros.scan(plasma, start, "k", k, method="predict-bt")
        assert track.complete, (norm, track.failed_point, track.failure)
        w = track.frequency if norm == 1 else track.frequency * kpar_rho
        if branch in ("ofh", "mirror"):
            assert max(abs(w.real)) < 1e-10
        if branch == "lc":
            assert max(abs(w.imag)) < 1e-10
        curves.append(w)
    check_curves(branch, kdi, *curves)


@pytest.mark.parametrize("harmonic", range(1, 6))
def test_bernstein_curve(harmonic):
    branch = f"b{harmonic}"
    markers = np.unique([m[2] for m in MARKERS[branch]])[::-1]
    # Follow the same harmonic from large k. The nearly constant frequency
    # in cyclotron units is a better predictor than the rapidly varying
    # thermal frequency. Insert four intermediate points between markers.
    steps = np.linspace(markers[:-1], markers[1:], 5, endpoint=False, axis=1)
    kdi = np.r_[steps.ravel(), markers[-1]]
    theta = 89.999
    curves = []
    for norm in (1, 2):
        w = 1.09 * harmonic
        curve = []
        for k in kdi:
            # beta_i_parallel = 1, so k rho_i_parallel = k d_i.
            factor = 1. if norm == 1 else k * np.sin(np.deg2rad(90. - theta))
            plasma = hydros.Plasma(k=k, theta=theta, nb=64, normalization=norm)
            root = hydros.solve(plasma, w / factor)
            assert root.success, (norm, k, root.status)
            w = root.frequency * factor
            assert harmonic < w.real < harmonic + .5
            curve.append(w)
        # Rates were not plotted. The last fifth-branch point has weak
        # finite-angle damping, verified by independent velocity integration.
        if harmonic == 5:
            assert w.imag == pytest.approx(-1.9515369e-5, abs=1e-10)
        else:
            assert max(abs(np.imag(curve))) < 1e-10
        curves.append(curve)
    check_curves(branch, kdi, *curves)
