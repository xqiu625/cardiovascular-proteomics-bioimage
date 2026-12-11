"""Small stage-entry checks: real table ingest and protected file publication."""
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace
import pytest
from platelet_cv.outputs import verify_manifest

ROOT = Path(__file__).resolve().parents[1]


def test_stage05_cli_and_output_receipt(tmp_path, monkeypatch):
    source = tmp_path/'protein.tsv'
    source.write_text('# metadata\ngene\tppm\nPF4\t100\nPPBP\t40\n')
    config = tmp_path/'local.yaml'; config.write_text('outputs:\n  overwrite: false\n')
    out = tmp_path/'protein.csv'
    monkeypatch.setattr(sys, 'argv', ['proteome_ingest.py', '--config', str(config), '--file', str(source),
        '--gene-col','gene','--value-col','ppm','--out',str(out)])
    stage = runpy.run_path(str(ROOT/'scripts/05_proteomics/code/proteome_ingest.py'))
    assert stage['main']() == 0
    assert verify_manifest(out.with_suffix('.manifest.json'))['inputs_sha256']
    before = out.read_bytes()
    with pytest.raises(FileExistsError): stage['main']()
    assert out.read_bytes() == before


def test_stage02_refuses_existing_file_before_computation(tmp_path, monkeypatch):
    data = tmp_path/'data'; (data/'interim').mkdir(parents=True); (data/'processed').mkdir()
    source = data/'interim/example.qc.h5ad'; source.write_text('input fixture')
    source.with_suffix('.manifest.json').write_text('{}')
    output = data/'processed/example.integrated.h5ad'; output.write_text('verified old result')
    config = tmp_path/'local.yaml'; config.write_text(f'paths:\n  data_root: {data}\noutputs:\n  overwrite: false\n')
    def must_not_read(path): pytest.fail('Stage 02 computed before refusing existing output')
    monkeypatch.setitem(sys.modules, 'anndata', SimpleNamespace(read_h5ad=must_not_read))
    monkeypatch.setattr(sys, 'argv', ['integrate.py','--config',str(config),'--dataset','example'])
    stage = runpy.run_path(str(ROOT/'scripts/02_integration/code/integrate.py'))
    with pytest.raises(FileExistsError): stage['main']()
    assert output.read_text() == 'verified old result'
