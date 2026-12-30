"""Input validation, output ownership, machine-readable metadata and maps."""
import json

import numpy as np
import pytest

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
    source.write_text("scan_type=DR-map\nk=.1\ntheta=60\nbeta=.25\nnormalization=1\n")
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
