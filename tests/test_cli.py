"""Input validation, output ownership, machine-readable metadata and maps."""
import json
import sys
import unicodedata

import numpy as np
import pytest

from src import dispersion as dr
from src.cli import main
from tools.PlotDR2d import read_map


SCAN = """theta = 60
beta = .25
gam = 5/3
normalization = 1
scanvar = k
scan_list1 = [.1, .11]
start = [.05, 0]
"""
MAP = "scan_type=DR-map\ntheta=60\nk=.1\nbeta=.25\nnormalization=1\n"


def test_preflight_safe_input_and_overwrite(tmp_path, capsys):
    source = tmp_path / 'case'
    folder = tmp_path / 'out'
    source.write_text(SCAN + 'k = 1.\n')
    args = [str(source), '--output-dir', str(folder)]
    assert main(args + ['--check']) == 0
    preview = capsys.readouterr().out
    assert "overridden" in preview and "Omega_ci" in preview
    assert not folder.exists()
    assert main(args) == 0
    output = folder / 'scan.log'
    data = np.loadtxt(output)
    meta = json.loads((folder / 'scan.log.json').read_text())
    assert meta['complete'] and meta['frequency_unit'] == 'Omega_ci'
    assert meta['first_state']['gam'] == 5/3
    assert meta['first_state']['k'] == .1
    assert len(meta['rows']) == len(data) == 2
    for row, raw in zip(meta['rows'], data):
        np.testing.assert_allclose(row['frequency'], raw[2:4], rtol=2e-8)
        assert row['ratios_valid'] and row['harmonic_error'] < 1e-12
    output.write_text("do not overwrite")
    with pytest.raises(SystemExit):
        main(args)
    assert output.read_text() == "do not overwrite"
    assert main(args + ['--overwrite']) == 0
    np.testing.assert_array_equal(data, np.loadtxt(output))


@pytest.mark.parametrize('bad, reason', [
    ('typo = 1', 'unknown key'),
    ('beta = .25', 'duplicate key'),
    ('nb = 3.5', 'expected an integer'),
    ('eta = abs(-.2)', 'eta'),
    ('logfile = scan.log', 'distinct'),
    ('logfile = scan.log/extra.log', 'distinct'),
    ('resultfile = ../case', 'inside --output-dir'),
])
def test_bad_input_does_not_create_outputs(tmp_path, capsys, bad, reason):
    source = tmp_path / 'case'
    folder = tmp_path / 'out'
    source.write_text(SCAN + bad)
    with pytest.raises(SystemExit) as exc:
        main([str(source), '--output-dir', str(folder), '--overwrite'])
    assert exc.value.code == 2
    assert reason in capsys.readouterr().err
    assert not folder.exists()


def test_rectangular_scaled_map_in_external_units(tmp_path):
    source = tmp_path / 'map'
    source.write_text(MAP)
    args = [str(source), '--output-dir', str(tmp_path), '--shape', '7', '4',
            '--real', '.045', '.055', '--imag', '-.003', '.001', '--scaled']
    assert main(args) == 0
    grid, values, normalization, scaled = read_map(tmp_path / 'DR2d.log')
    assert normalization == 1 and scaled
    assert grid.shape == values.shape == (4, 7)
    assert grid[0, 0] == pytest.approx(.045-.003j)
    assert grid[-1, -1] == pytest.approx(.055+.001j)
    assert np.all((values >= 0) & (values <= 1.))
    bad = tmp_path / 'broken'
    bad.write_text((tmp_path / 'DR2d.log').read_text().splitlines()[0] + '\n0 0 1\n')
    with pytest.raises(ValueError):
        read_map(bad)


def test_failed_first_root_reports_status(tmp_path):
    source = tmp_path / 'case'
    source.write_text("theta=60\nscanvar=k\nscan_list1=[1.3]\nnb=1\nstart=[.78,-.61]")
    assert main([str(source), '--output-dir', str(tmp_path)]) == 1
    meta = json.loads((tmp_path / 'scan.log.json').read_text())
    assert not meta['complete'] and meta['rows'] == []
    assert 'harmonic' in meta['failure']
    assert meta['failed_point'] == [1.3]


def test_bad_parent_preserves_existing_result_even_with_overwrite(tmp_path):
    source = tmp_path / 'case'
    source.write_text(SCAN + 'logfile = log/extra.log')
    (tmp_path / 'log').write_text('regular file')
    result = tmp_path / 'scan.log'
    result.write_text('preserve')
    with pytest.raises(SystemExit):
        main([str(source), '--output-dir', str(tmp_path), '--overwrite'])
    assert result.read_text() == 'preserve'


def test_saved_plot_and_rectangular_map_round_trip(tmp_path, monkeypatch):
    pytest.importorskip('matplotlib')
    monkeypatch.setenv('MPLCONFIGDIR', str(tmp_path / 'cache'))
    source = tmp_path / 'case'
    source.write_text(SCAN)
    args = [str(source), '--output-dir', str(tmp_path)]
    assert main(args + ['--plot', 'scan.png']) == 0
    assert (tmp_path / 'scan.png').read_bytes().startswith(b'\x89PNG')
    source.write_text('scan_type=DR-map\ntheta=60\nk=.1\nbeta=.25\nnormalization=1')
    assert main(args + ['--shape', '7', '4', '--overwrite', '--plot', 'map.png']) == 0
    grid, values, normalization, scaled = read_map(tmp_path / 'DR2d.log')
    assert normalization == 1 and not scaled
    assert grid.shape == values.shape == (4, 7)
    assert grid[-1, -1].real == pytest.approx(3 * .1 * .5 * .5)
    assert (tmp_path / 'map.png').read_bytes().startswith(b'\x89PNG')


@pytest.mark.skipif(sys.platform != 'darwin', reason='Darwin output path policy')
@pytest.mark.parametrize('option', ['--check', '--overwrite'])
def test_unicode_output_aliases_are_rejected(tmp_path, capsys, option):
    nfc = 'Alfvén.log'
    nfd = unicodedata.normalize('NFD', nfc)
    source = tmp_path / 'case'
    folder = tmp_path / 'out'
    source.write_text(SCAN + f'resultfile = "{nfc}"\nlogfile = "{nfd}"\n')
    with pytest.raises(SystemExit) as exc:
        main([str(source), '--output-dir', str(folder), option])
    assert exc.value.code == 2
    assert 'distinct' in capsys.readouterr().err
    assert not folder.exists()


@pytest.mark.parametrize('option', ['--check', '--overwrite'])
def test_unrepresentable_map_grid_is_rejected_before_outputs(tmp_path, capsys, option):
    source = tmp_path / 'case'
    source.write_text(MAP)
    folder = tmp_path / 'out'
    args = [str(source), '--output-dir', str(folder), '--shape', '3', '2',
            '--real', '600000000', '600000000.0000001', option]
    with pytest.raises(SystemExit) as exc:
        main(args)
    assert exc.value.code == 2
    assert 'distinct' in capsys.readouterr().err
    assert not folder.exists()


@pytest.fixture
def fail_large_bessel_band(monkeypatch):
    # AMOS can return nonfinite coefficients at large b. Reproduce the
    # failure without depending on the exact cutoff in the installed SciPy.
    ive = dr.ive

    def scaled_bessel(orders, b):
        if b > 1:
            return np.full(orders.shape, np.nan)
        return ive(orders, b)

    monkeypatch.setattr(dr, 'ive', scaled_bessel)


def test_point_setup_error_returns_failure(fail_large_bessel_band):
    root = dr.solve(dr.Plasma(k=60000., theta=60.), 1.)
    assert not root.success and 'Bessel' in root.status
    assert np.isnan(root.frequency)


def test_scan_setup_error_preserves_accepted_prefix(tmp_path, capsys, fail_large_bessel_band):
    source = tmp_path / 'case'
    source.write_text(SCAN.replace('[.1, .11]', '[.1, 60000]'))
    assert main([str(source), '--output-dir', str(tmp_path)]) == 1
    meta = json.loads((tmp_path / 'scan.log.json').read_text())
    row, = meta['rows']
    assert not meta['complete']
    assert meta['requested'] == 2 and meta['failed_point'] == [60000]
    assert 'Bessel' in meta['failure']
    assert 'Bessel' in capsys.readouterr().err
    data = np.loadtxt(tmp_path / 'scan.log', ndmin=2)
    assert data.shape == (1, 8)
    assert row['point'] == [data[0, 0]] == [.1]
    np.testing.assert_allclose(row['frequency'], data[0, 2:4], rtol=2e-8)


def test_map_setup_error_writes_readable_mask(tmp_path, capsys, fail_large_bessel_band):
    source = tmp_path / 'case'
    source.write_text(MAP.replace('k=.1', 'k=60000'))
    args = [str(source), '--output-dir', str(tmp_path), '--shape', '3', '2',
            '--real', '.045', '.055', '--imag', '-.003', '.001', '--scaled']
    assert main(args) == 1
    path = tmp_path / 'DR2d.log'
    grid, values, normalization, scaled = read_map(path)
    assert grid.shape == values.shape == (2, 3)
    assert normalization == 1 and scaled
    assert grid[0, 0] == pytest.approx(.045 - .003j)
    assert grid[-1, -1] == pytest.approx(.055 + .001j)
    assert np.isnan(values).all()
    meta = json.loads(path.with_suffix('.log.json').read_text())
    assert not meta['complete'] and meta['masked'] == values.size
    diagnostic = '\n'.join((capsys.readouterr().err, (tmp_path / 'output.log').read_text()))
    assert 'Bessel' in diagnostic


def test_individual_map_masks_preserve_resolved_cells(tmp_path):
    source = tmp_path / 'case'
    source.write_text(MAP)
    args = [str(source), '--output-dir', str(tmp_path), '--shape', '3', '2',
            '--real', '.045', '.055', '--imag', '-.6', '.001', '--scaled']
    assert main(args) == 1
    path = tmp_path / 'DR2d.log'
    grid, values, normalization, scaled = read_map(path)
    assert grid.shape == values.shape == (2, 3)
    assert np.isnan(values[0]).all() and np.isfinite(values[1]).all()
    meta = json.loads(path.with_suffix('.log.json').read_text())
    assert not meta['complete'] and meta['masked'] == 3
