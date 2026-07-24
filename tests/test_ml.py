import sys
from pathlib import Path
import pytest
pytest.importorskip("sklearn")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from platelet_cv import auc_binary  # noqa: E402


def test_auc_binary_perfect_and_single_class():
    y = ["NPR", "NPR", "PR", "PR"]
    assert auc_binary(y, [0.1, 0.2, 0.8, 0.9], "PR") == 1.0
    import math
    assert math.isnan(auc_binary(["PR", "PR"], [0.5, 0.6], "PR"))  # single class -> nan
