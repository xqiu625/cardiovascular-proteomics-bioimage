import sys
from pathlib import Path
import pytest
pytest.importorskip("pandas")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from platelet_cv import composition_table  # noqa: E402


def test_composition_table_fractions():
    sub = ["0", "0", "1", "0", "1", "1"]
    cond = ["PR", "PR", "PR", "NPR", "NPR", "NPR"]
    comp = composition_table(sub, cond)
    assert abs(comp.loc["PR", "0"] - 2 / 3) < 1e-9   # PR: 0,0,1
    assert abs(comp.loc["NPR", "1"] - 2 / 3) < 1e-9  # NPR: 0,1,1
    import numpy as np
    assert np.allclose(comp.sum(axis=1).values, 1.0)
