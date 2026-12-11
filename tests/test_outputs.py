import json
from pathlib import Path
import pytest
from platelet_cv.outputs import publish_run, verify_manifest


def test_refuses_overwrite_and_keeps_other_outputs(tmp_path):
    old, fresh, receipt = [tmp_path / n for n in ['old.csv', 'new.csv', 'run.json']]
    old.write_text('original')
    with pytest.raises(FileExistsError):
        with publish_run([old, fresh], {}, [], receipt):
            pytest.fail('must fail before computation')
    assert old.read_text() == 'original' and not fresh.exists() and not receipt.exists()
    assert not list(tmp_path.glob('*.lock'))


def test_failed_writer_leaves_old_results_and_receipt(tmp_path):
    out, receipt = tmp_path/'a.csv', tmp_path/'run.json'
    out.write_text('original'); receipt.write_text('old manifest')
    with pytest.raises(RuntimeError):
        with publish_run([out], {'outputs': {'overwrite': True}}, [], receipt) as staged:
            staged[out].write_text('partial')
            raise RuntimeError('failed')
    assert out.read_text() == 'original' and receipt.read_text() == 'old manifest'
    assert not list(tmp_path.glob('.pending-*'))


def test_manifest_detects_changed_output_and_input(tmp_path):
    source, out, receipt = [tmp_path/n for n in ['input', 'output', 'receipt.json']]
    source.write_text('data')
    with publish_run([out], {}, [source], receipt) as staged:
        staged[out].write_text('result')
    assert verify_manifest(receipt)['inputs_sha256']
    out.write_text('tampered')
    with pytest.raises(ValueError, match='match manifest'):
        verify_manifest(receipt)
    with pytest.raises(RuntimeError, match='input changed'):
        with publish_run([out], {'outputs': {'overwrite': True}}, [source], receipt) as staged:
            staged[out].write_text('new'); source.write_text('changed')
    assert out.read_text() == 'tampered'


def test_concurrent_writer_is_refused(tmp_path):
    out, receipt = tmp_path/'a', tmp_path/'run.json'
    with publish_run([out], {}, [], receipt) as staged:
        with pytest.raises(FileExistsError):
            with publish_run([out], {}, [], receipt):
                pytest.fail('a concurrent writer acquired the same outputs')
        staged[out].write_text('complete')
    assert out.read_text() == 'complete'


def test_input_cannot_be_overwritten(tmp_path):
    source = tmp_path/'input'; source.write_text('original')
    with pytest.raises(ValueError, match='replace an input'):
        with publish_run([source], {'outputs': {'overwrite': True}}, [source], tmp_path/'run.json'):
            pass
    assert source.read_text() == 'original'


def test_relative_keys_and_required_manifest_output(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    out, receipt = Path('result.csv'), Path('run.json')
    with publish_run([out], {}, [], receipt) as staged:
        staged[out].write_text('result')
    verify_manifest(receipt, required_output=out)
    with pytest.raises(ValueError, match='not certified'):
        verify_manifest(receipt, required_output=tmp_path/'uncertified')
