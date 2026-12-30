"""The implemented causal continuation requires positive nonzero k components."""
import io
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import dispersion as dr
import scan_tools as scans


@pytest.mark.parametrize('mode,kperp,kpar,angle', [
    (1, .43, -.2, 0), (1, .43, 0, 0), (1, 0, .2, 0),
    (2, 0, 0, 0), (2, 0, 0, 90), (2, 0, 0, 100),
])
def test_unsupported_wavevectors(mode, kperp, kpar, angle):
    p = [mode, kperp, kpar, 1., 1., 1., 1., 0., 64, angle, .1]
    dr.init(p, io.StringIO())
    with pytest.raises(ValueError, match='theta|kpar|kperp'):
        dr.DR_Solve(p, [1., 0.])


def test_invalid_last_point_rejected_before_writing(tmp_path):
    p = [2, 0., 0., 1., 1., 1., 1., 0., 64, 60., .1]
    path = tmp_path / 'results'
    with pytest.raises(ValueError, match='theta'):
        scans.HYDROS(p, [1., 0.], ['theta', 2, (60., 90.), 0, []],
                     ['k', 1, (0, 1), 0, []], normalization=2,
                     outfilename=tmp_path / 'log', scanfilename=path)
    assert not path.exists()


def test_resampling_preserves_physical_domain():
    eta, k = scans.setup_xarray([.00005, .0001, .02], [.05, .1, 1.],
                                None, None, 0, 0, 21, 21, '1d')
    for axis in (eta, k):
        assert np.all(np.diff(axis) > 0) and np.min(axis) > 0


def test_map_inertial_and_thermal_axes_match(tmp_path):
    p = [2, 0., 0., .25, 1., 1., 1., 0., 64, 60., .1]
    factor = .1 * .5 * .5
    axes = dict(np=(5, 3), outfilename=tmp_path / 'map.log')
    w, values = dr.PlotDR2d(p, normalization=1, cntr=(.05, -.01),
                            raxis=.025, iaxis=.01, **axes)
    p[-1] *= .5
    internal, reference = dr.PlotDR2d(p, normalization=2, cntr=(2., -.4),
                                     raxis=1., iaxis=.4, **axes)
    np.testing.assert_allclose(w, internal * factor)
    np.testing.assert_allclose(values, reference, rtol=1e-10)
