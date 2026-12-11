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


def test_held_out_cells_cannot_change_training_features():
    import numpy as np
    from platelet_cv.ml import fold_features
    X = np.random.default_rng(3).poisson(4, size=(16, 8))
    tr, te = np.arange(12), np.arange(12, 16)
    a, _, genes, model = fold_features(X, tr, te, n_genes=4, n_pcs=3)
    changed = X.copy(); changed[te] = 1000 * changed[te] + np.arange(8)
    b, _, other_genes, other_model = fold_features(changed, tr, te, n_genes=4, n_pcs=3)
    assert np.array_equal(genes, other_genes)
    assert np.allclose(a, b) and np.allclose(model.components_, other_model.components_)


def test_donor_folds_handle_unequal_cell_counts_and_validate_labels():
    import numpy as np
    from platelet_cv.ml import donor_splits
    groups = np.repeat(np.arange(10), [1, 2, 10, 30, 70, 2, 20, 3, 80, 4])
    y = np.where(groups < 5, 'NPR', 'PR')
    seen = []
    for tr, te in donor_splits(y, groups):
        assert not set(groups[tr]) & set(groups[te])
        assert len(set(y[te])) == 2
        seen.extend(set(groups[te]))
    assert sorted(seen) == list(range(10))
    broken = y.copy(); broken[2] = 'PR'
    with pytest.raises(ValueError, match='inconsistent'):
        list(donor_splits(broken, groups))
    with pytest.raises(ValueError, match='n_splits donors'):
        list(donor_splits(y, groups, n_splits=6))


def test_precomputed_joint_embeddings_are_rejected():
    from types import SimpleNamespace
    from platelet_cv.ml import cell_features
    with pytest.raises(ValueError, match='Rerun Stage 01'):
        cell_features(SimpleNamespace(uns={}))


def test_pseudobulk_logreg_cv_and_donor_oof():
    import numpy as np
    from platelet_cv.ml import pseudobulk_logreg_cv, _donor_sample_weights
    rng = np.random.default_rng(11)
    donors = np.repeat([f'D{i}' for i in range(6)], [10, 20, 30, 10, 20, 30])
    y = np.where(np.isin(donors, ['D0', 'D1', 'D2']), 'NPR', 'PR')
    X = rng.poisson(3, size=(len(y), 12))
    X[y == 'PR', :3] += 10
    rows, oof = pseudobulk_logreg_cv(X, y, donors, n_splits=3, pos_label='PR',
                                     n_genes=8, n_pcs=4, min_cells=2, return_oof=True)
    assert len(rows) == 3 and len(oof) == 6
    assert all(r['auc'] == 1.0 for r in rows)
    w = _donor_sample_weights(donors)
    assert np.isclose(w.mean(), 1.0)
    # Each donor's total weight is identical despite 10 vs 30 cells
    totals = [w[donors == d].sum() for d in np.unique(donors)]
    assert np.allclose(totals, totals[0])
    # Held-out perturbation must not affect pseudobulk training predictions on other folds
    X_mod = X.copy()
    X_mod[donors == 'D0'] = 0
    X_mod[donors == 'D0', 0] = 5
    rows_a, oof_a = pseudobulk_logreg_cv(X, y, donors, n_splits=3, pos_label='PR',
                                         n_genes=8, n_pcs=30, min_cells=2, return_oof=True)
    rows_b, oof_b = pseudobulk_logreg_cv(X_mod, y, donors, n_splits=3, pos_label='PR',
                                         n_genes=8, n_pcs=30, min_cells=2, return_oof=True)
    # Fold where D0 is in test must still leave the other test donor's probability identical
    d0_fold = next(o['fold'] for o in oof_a if o['donor'] == 'D0')
    other_a = [o['mean_prob'] for o in oof_a if o['fold'] == d0_fold and o['donor'] != 'D0']
    other_b = [o['mean_prob'] for o in oof_b if o['fold'] == d0_fold and o['donor'] != 'D0']
    assert np.allclose(other_a, other_b)
