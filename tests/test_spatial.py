"""Unit tests for A5 spatial feature-engineering (pure; no spatialproteomics/squidpy)."""
import sys
from pathlib import Path
import numpy as np
import pytest

pytest.importorskip("pandas")
pytest.importorskip("sklearn")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from platelet_cv import composition_features, fit_lda  # noqa: E402


def test_composition_features_fractions_sum_to_one():
    ct = ["B", "T", "B", "Myeloid", "T", "T"]
    sid = ["s1", "s1", "s1", "s2", "s2", "s2"]
    comp = composition_features(ct, sid)
    assert set(comp.index) == {"s1", "s2"}
    assert np.allclose(comp.sum(axis=1).values, 1.0)
    assert abs(comp.loc["s1", "B"] - 2 / 3) < 1e-9
    assert abs(comp.loc["s2", "T"] - 2 / 3) < 1e-9  # s2 = Myeloid,T,T


def test_fit_lda_separates_two_classes():
    import pandas as pd
    # two clearly separated groups in a 2-feature composition space
    rng = np.random.RandomState(0)
    a = rng.normal([0.8, 0.2], 0.02, size=(10, 2))
    b = rng.normal([0.2, 0.8], 0.02, size=(10, 2))
    X = pd.DataFrame(np.vstack([a, b]), columns=["ctA", "ctB"])
    y = ["early"] * 10 + ["advanced"] * 10
    lda, Z = fit_lda(X, y)
    assert lda.score(X.values, y) == 1.0
    assert Z.shape[0] == 20
