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


def test_graph_and_permutations_receive_identical_sections(monkeypatch):
    from types import SimpleNamespace
    import pandas as pd
    from platelet_cv import spatial_stats
    calls = {}
    def graph(a, **kwargs): calls['graph'] = kwargs
    def enrichment(a, **kwargs): calls['enrichment'] = kwargs
    monkeypatch.setitem(sys.modules, 'squidpy', SimpleNamespace(gr=SimpleNamespace(
        spatial_neighbors=graph, nhood_enrichment=enrichment)))
    a = SimpleNamespace(n_obs=8, obs=pd.DataFrame({'cell_type':['A','B']*4,
        'original_sample':['one']*4+['two']*4}), obsm={'spatial': np.arange(16).reshape(8,2)})
    assert spatial_stats(a) is a
    assert calls['graph']['library_key'] == calls['enrichment']['library_key'] == 'original_sample'
    a.obs.loc[0, 'original_sample'] = np.nan
    with pytest.raises(ValueError, match='complete'):
        spatial_stats(a)


def test_ripley_uses_type_count_and_common_window():
    from platelet_cv import ripley_label_envelope
    from scipy.spatial import ConvexHull
    from scipy.spatial.distance import pdist
    points = np.random.default_rng(7).uniform(0, 10, (30, 2))
    labels = np.array(['A']*8+['B']*22)
    table = ripley_label_envelope(points, labels, n_simulations=20)
    a = table[table.cell_type == 'A']
    distances = pdist(points[:8]); area = ConvexHull(points).volume
    expected = [np.sqrt(area * 2 * np.sum(distances <= r) / (8*7) / np.pi)-r for r in a.radius_um]
    assert np.allclose(a.L_minus_r, expected)
    assert np.all(a.label_null_low <= a.label_null_high)
    scaled = ripley_label_envelope(points*2, labels, n_simulations=20)
    assert np.allclose(scaled.L_minus_r, table.L_minus_r*2)
    assert np.allclose(scaled.label_null_low, table.label_null_low*2)
