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


def test_nhood_log_oe_is_scale_invariant_and_symmetric():
    from types import SimpleNamespace
    import pandas as pd
    from platelet_cv import nhood_log_oe
    # Two sections with identical edge proportions but 10x different cell counts
    obs1 = np.array([[40.0, 10.0], [10.0, 40.0]])
    a1 = SimpleNamespace(
        n_obs=100,
        obs=pd.DataFrame({"cell_type": pd.Categorical(["A"] * 50 + ["B"] * 50)}),
        uns={"cell_type_nhood_enrichment": {"count": obs1}},
    )
    obs2 = obs1 * 10.0
    a2 = SimpleNamespace(
        n_obs=1000,
        obs=pd.DataFrame({"cell_type": pd.Categorical(["A"] * 500 + ["B"] * 500)}),
        uns={"cell_type_nhood_enrichment": {"count": obs2}},
    )
    l1, _, _ = nhood_log_oe(a1, pseudocount=0.0)
    l2, _, _ = nhood_log_oe(a2, pseudocount=0.0)
    assert l1.loc["A", "A"] > 0 and l1.loc["A", "B"] < 0
    assert np.allclose(l1.values, l2.values, atol=0.03)


def test_patient_group_summary_detects_pairing_and_computes_bh_fdr():
    import pandas as pd
    from platelet_cv import bh_fdr, patient_group_summary
    q = bh_fdr([0.01, 0.04, np.nan, 0.20])
    assert np.isnan(q[2])
    assert np.allclose(q[[0, 1, 3]], [0.03, 0.06, 0.20])

    rows = []
    # P1..P4 are paired across Control and Plaque; P5..P6 are Plaque-only
    for i, (vc, vp) in enumerate([(0.1, 0.4), (0.12, 0.45), (0.08, 0.38), (0.11, 0.42)], start=1):
        rows.append({"patient": f"P{i}", "group": "Control", "cell_type": "Macrophage", "fraction": vc})
        rows.append({"patient": f"P{i}", "group": "Plaque", "cell_type": "Macrophage", "fraction": vp})
    for i, vp in enumerate([0.41, 0.46], start=5):
        rows.append({"patient": f"P{i}", "group": "Plaque", "cell_type": "Macrophage", "fraction": vp})
    out = patient_group_summary(pd.DataFrame(rows), "fraction", "group", "Control", "Plaque", ["cell_type"])
    r = out.iloc[0]
    assert r["n_paired_patients"] == 4 and bool(r["is_partially_paired"]) is True
    assert r["paired_median_diff_Plaque_minus_Control"] > 0.25
    assert np.isfinite(r["wilcoxon_paired_p"]) and np.isfinite(r["mwu_q_bh"])
