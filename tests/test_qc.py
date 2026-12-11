"""Unit tests for platelet_cv pure helpers + config loader (no scanpy needed)."""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from platelet_cv import marker_score, platelet_gate, load_config  # noqa: E402


def test_marker_score_selects_markers():
    genes = ["PF4", "PPBP", "PTPRC", "FOO"]
    X = np.array([[10.0, 8.0, 0.0, 1.0],    # platelet-like
                  [0.0, 0.0, 12.0, 1.0]])   # leukocyte-like
    plt = marker_score(X, genes, ["PF4", "PPBP"])
    leu = marker_score(X, genes, ["PTPRC"])
    assert plt[0] == 9.0 and plt[1] == 0.0
    assert leu[0] == 0.0 and leu[1] == 12.0


def test_marker_score_missing_markers_returns_zeros():
    genes = ["A", "B"]
    X = np.ones((3, 2))
    assert np.all(marker_score(X, genes, ["NOPE"]) == 0.0)


def test_platelet_gate():
    plt = np.array([9.0, 0.0, 2.0])
    leu = np.array([0.0, 12.0, 1.0])
    assert list(platelet_gate(plt, leu)) == [True, False, True]


def test_load_config_overlays_defaults(tmp_path):
    (tmp_path / "defaults.yaml").write_text("qc:\n  min_genes: 200\n  max_pct_mito: 20\n")
    (tmp_path / "hpcc.yaml").write_text("qc:\n  max_pct_mito: 10\nenv: hpcc\n")
    cfg = load_config(tmp_path / "hpcc.yaml")
    assert cfg["qc"]["min_genes"] == 200      # from defaults
    assert cfg["qc"]["max_pct_mito"] == 10     # overridden
    assert cfg["env"] == "hpcc"


def test_missing_or_non_mapping_config_is_rejected(tmp_path):
    import pytest
    with pytest.raises(FileNotFoundError):
        load_config(tmp_path/'missing.yaml')
    bad = tmp_path/'bad.yaml'; bad.write_text('[]')
    with pytest.raises(ValueError, match='mapping'):
        load_config(bad)
