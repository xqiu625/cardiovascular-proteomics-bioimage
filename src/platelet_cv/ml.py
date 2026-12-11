"""PR/NPR classification: split donors before learning genes, PCA or scaling."""
from __future__ import annotations
import numpy as np


def auc_binary(y_true, y_score, pos_label) -> float:
    from sklearn.metrics import roc_auc_score
    yb = (np.asarray(y_true) == pos_label).astype(int)
    if len(yb) == 0 or yb.min() == yb.max():
        return float("nan")
    return float(roc_auc_score(yb, np.asarray(y_score)))


def cell_features(adata, label="condition", group="sample"):
    """Return raw QC counts, labels and donors; joint embeddings are not accepted."""
    if adata.uns.get("qc_gene_filter") != "none_per_cell_qc_v2":
        raise ValueError("Rerun Stage 01: ML requires per-cell QC without pooled gene filtering")
    if adata.obs[[label, group]].isna().any().any():
        raise ValueError("Every cell requires a label and donor")
    return adata.X.copy(), adata.obs[label].astype(str).to_numpy(), adata.obs[group].astype(str).to_numpy()


def donor_splits(y, groups, n_splits=5, seed=42):
    """Stratify donor records, then map disjoint donors back to their cells."""
    from sklearn.model_selection import StratifiedKFold
    y, groups = np.asarray(y), np.asarray(groups)
    if len(y) != len(groups) or n_splits < 2:
        raise ValueError("Labels/groups must align and n_splits must be at least two")
    donors = np.unique(groups)
    labels = []
    for donor in donors:
        values = np.unique(y[groups == donor])
        if len(values) != 1:
            raise ValueError(f"Donor {donor} has inconsistent labels")
        labels.append(values[0])
    classes, counts = np.unique(labels, return_counts=True)
    if len(classes) != 2 or counts.min() < n_splits:
        raise ValueError("Binary CV needs at least n_splits donors in each class")
    splitter = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, te in splitter.split(donors, labels):
        yield np.flatnonzero(np.isin(groups, donors[tr])), np.flatnonzero(np.isin(groups, donors[te]))


def fold_features(counts, tr, te, n_genes=2000, n_pcs=30, min_cells=3, seed=42):
    """Select genes by training log-expression variance and fit training-only PCA.

    shortcut: selected genes are dense for PCA; use a sparse projection for atlases beyond laptop memory.
    """
    from scipy import sparse
    from sklearn.decomposition import PCA
    if min(n_genes, n_pcs, min_cells) < 1:
        raise ValueError("Gene, component and minimum-cell counts must be positive")
    counts = sparse.csr_matrix(counts, dtype=float)
    if (not np.isfinite(counts.data).all() or (counts.data < 0).any()
            or not np.allclose(counts.data, np.rint(counts.data))):
        raise ValueError("ML input must contain finite, nonnegative raw counts")
    if np.intersect1d(tr, te).size:
        raise ValueError("Training and test rows overlap")
    def normalize(x):
        totals = np.asarray(x.sum(axis=1)).ravel()
        if (totals <= 0).any():
            raise ValueError("Empty count rows are not valid ML cells")
        x = x.multiply((1e4 / totals)[:, None]).tocsr()
        x.data = np.log1p(x.data)
        return x
    train, test = normalize(counts[tr]), normalize(counts[te])
    variance = np.asarray(train.power(2).mean(axis=0)).ravel() - np.asarray(train.mean(axis=0)).ravel() ** 2
    valid = (np.asarray((counts[tr] > 0).sum(axis=0)).ravel() >= min_cells) & (variance > 1e-12)
    genes = np.flatnonzero(valid)
    genes = genes[np.argsort(-variance[genes], kind="stable")[:n_genes]]
    components = min(n_pcs, len(tr) - 1, len(genes))
    if components < 1:
        raise ValueError("Insufficient training cells or variable genes")
    pca = PCA(n_components=components, svd_solver="full", random_state=seed)
    Xtr = pca.fit_transform(train[:, genes].toarray())
    Xte = pca.transform(test[:, genes].toarray())
    return Xtr, Xte, genes, pca


def _donor_sample_weights(groups_train) -> np.ndarray:
    """Inverse donor-size weights normalized to mean 1 so each donor contributes equally."""
    groups_train = np.asarray(groups_train)
    donors, counts = np.unique(groups_train, return_counts=True)
    inv = {d: 1.0 / c for d, c in zip(donors, counts)}
    w = np.array([inv[g] for g in groups_train], dtype=float)
    return w * (len(w) / w.sum())


def _donor_oof_rows(model_name, fold_idx, groups_te, y_te, probs, pos_label):
    rows = []
    for donor in sorted(set(groups_te)):
        mask = groups_te == donor
        rows.append({
            "model": model_name,
            "fold": int(fold_idx),
            "donor": str(donor),
            "true_label": str(y_te[mask][0]),
            "y_true": int(y_te[mask][0] == pos_label),
            "positive_label": str(pos_label),
            "n_cells": int(mask.sum()),
            "mean_prob": float(np.mean(probs[mask])),
            "median_prob": float(np.median(probs[mask])),
        })
    return rows


def xgb_group_cv(X, y, groups, n_splits=5, pos_label=None, seed=42, return_oof=False, **feature_params):
    import xgboost as xgb
    y, groups = np.asarray(y), np.asarray(groups)
    pos = sorted(set(y))[-1] if pos_label is None else pos_label
    if pos not in set(y):
        raise ValueError("Positive label is absent")
    yb = (y == pos).astype(int)
    rows, oof = [], []
    for i, (tr, te) in enumerate(donor_splits(y, groups, n_splits, seed)):
        Xtr, Xte, genes, _ = fold_features(X, tr, te, seed=seed, **feature_params)
        sw = _donor_sample_weights(groups[tr])
        clf = xgb.XGBClassifier(n_estimators=200, max_depth=4, learning_rate=0.05,
                                subsample=0.8, colsample_bytree=0.8, eval_metric="logloss",
                                random_state=seed, n_jobs=1)
        clf.fit(Xtr, yb[tr], sample_weight=sw)
        p = clf.predict_proba(Xte)[:, 1]
        rows.append({"model": "xgboost", "fold": i, "n_test_cells": int(len(te)),
                     "n_genes": len(genes), "train_donors": ",".join(sorted(set(groups[tr]))),
                     "test_donors": ",".join(sorted(set(groups[te]))), "positive_label": pos,
                     "auc": auc_binary(y[te], p, pos)})
        oof.extend(_donor_oof_rows("xgboost", i, groups[te], y[te], p, pos))
    return (rows, oof) if return_oof else rows


def dnn_group_cv(X, y, groups, n_splits=5, pos_label=None, seed=42, epochs=80, batch_size=128,
                 return_oof=False, **feature_params):
    import torch
    from torch import nn
    from sklearn.preprocessing import StandardScaler
    y, groups = np.asarray(y), np.asarray(groups)
    pos = sorted(set(y))[-1] if pos_label is None else pos_label
    if pos not in set(y):
        raise ValueError("Positive label is absent")
    yb = (y == pos).astype("float32")
    rows, oof = [], []
    for i, (tr, te) in enumerate(donor_splits(y, groups, n_splits, seed)):
        torch.manual_seed(seed + i)
        rng = np.random.default_rng(seed + i)
        Xtr, Xte, genes, _ = fold_features(X, tr, te, seed=seed, **feature_params)
        scaler = StandardScaler().fit(Xtr)
        Xtr_t = torch.tensor(scaler.transform(Xtr), dtype=torch.float32)
        Xte_t = torch.tensor(scaler.transform(Xte), dtype=torch.float32)
        ytr_t = torch.tensor(yb[tr]).unsqueeze(1)
        wtr_t = torch.tensor(_donor_sample_weights(groups[tr]), dtype=torch.float32).unsqueeze(1)
        net = nn.Sequential(nn.Linear(Xtr_t.shape[1], 64), nn.ReLU(), nn.Dropout(0.3),
                            nn.Linear(64, 32), nn.ReLU(), nn.Dropout(0.2), nn.Linear(32, 1))
        opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-3)
        lossf = nn.BCEWithLogitsLoss(reduction="none")
        n_tr = Xtr_t.shape[0]
        bs = min(batch_size, n_tr)
        net.train()
        for _ in range(epochs):
            perm = rng.permutation(n_tr)
            for start in range(0, n_tr, bs):
                idx = perm[start:start + bs]
                opt.zero_grad()
                loss = (lossf(net(Xtr_t[idx]), ytr_t[idx]) * wtr_t[idx]).mean()
                loss.backward()
                opt.step()
        net.eval()
        with torch.no_grad():
            p = torch.sigmoid(net(Xte_t)).numpy().ravel()
        rows.append({"model": "dnn", "fold": i, "n_test_cells": int(len(te)),
                     "n_genes": len(genes), "train_donors": ",".join(sorted(set(groups[tr]))),
                     "test_donors": ",".join(sorted(set(groups[te]))), "positive_label": pos,
                     "auc": auc_binary(y[te], p, pos)})
        oof.extend(_donor_oof_rows("dnn", i, groups[te], y[te], p, pos))
    return (rows, oof) if return_oof else rows


def pseudobulk_logreg_cv(X, y, groups, n_splits=5, pos_label=None, seed=42, return_oof=False,
                         **feature_params):
    """Donor-level pseudobulk L2 logistic regression baseline on the same donor folds.

    Computes donor-level log1p(CP10K) pseudobulk expression strictly inside each training
    fold before gene variance selection and PCA (capped at n_train_donors - 1), avoiding
    high-cell-count donors dominating the PCA basis.
    """
    from scipy import sparse
    from sklearn.decomposition import PCA
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler

    y, groups = np.asarray(y), np.asarray(groups)
    pos = sorted(set(y))[-1] if pos_label is None else pos_label
    if pos not in set(y):
        raise ValueError("Positive label is absent")
    counts = sparse.csr_matrix(X, dtype=float)
    if (not np.isfinite(counts.data).all() or (counts.data < 0).any()
            or not np.allclose(counts.data, np.rint(counts.data))):
        raise ValueError("ML input must contain finite, nonnegative raw counts")
    n_genes = int(feature_params.get("n_genes", 2000))
    n_pcs = int(feature_params.get("n_pcs", 30))
    min_cells = int(feature_params.get("min_cells", 3))
    if min(n_genes, n_pcs, min_cells) < 1:
        raise ValueError("Gene, component and minimum-cell counts must be positive")

    def _donor_pseudobulk(idx, donor_list):
        sub = counts[idx]
        sub_groups = groups[idx]
        rows_pb = []
        for d in donor_list:
            d_sub = sub[sub_groups == d]
            totals = np.asarray(d_sub.sum(axis=1)).ravel()
            if (totals <= 0).any():
                raise ValueError("Empty count rows are not valid ML cells")
            norm = d_sub.multiply((1e4 / totals)[:, None]).tocsr()
            norm.data = np.log1p(norm.data)
            rows_pb.append(np.asarray(norm.mean(axis=0)).ravel())
        return np.vstack(rows_pb)

    rows, oof = [], []
    for i, (tr, te) in enumerate(donor_splits(y, groups, n_splits, seed)):
        tr_donors = sorted(set(groups[tr]))
        te_donors = sorted(set(groups[te]))
        pb_tr_raw = _donor_pseudobulk(tr, tr_donors)
        pb_te_raw = _donor_pseudobulk(te, te_donors)
        var_tr = pb_tr_raw.var(axis=0)
        valid = (np.asarray((counts[tr] > 0).sum(axis=0)).ravel() >= min_cells) & (var_tr > 1e-12)
        genes = np.flatnonzero(valid)
        genes = genes[np.argsort(-var_tr[genes], kind="stable")[:n_genes]]
        components = min(n_pcs, len(tr_donors) - 1, len(genes))
        if components < 1:
            raise ValueError("Insufficient training donors or variable genes for pseudobulk PCA")
        scaler = StandardScaler().fit(pb_tr_raw[:, genes])
        pca = PCA(n_components=components, svd_solver="full", random_state=seed)
        pb_tr = pca.fit_transform(scaler.transform(pb_tr_raw[:, genes]))
        pb_te = pca.transform(scaler.transform(pb_te_raw[:, genes]))
        y_pb_tr = np.array([int(y[tr][groups[tr] == d][0] == pos) for d in tr_donors])
        clf = LogisticRegression(C=0.5, max_iter=1000, random_state=seed)
        clf.fit(pb_tr, y_pb_tr)
        p_donor = clf.predict_proba(pb_te)[:, 1]
        p_cell = np.zeros(len(te), dtype=float)
        for d, prob in zip(te_donors, p_donor):
            mask = groups[te] == d
            p_cell[mask] = prob
            oof.append({
                "model": "pseudobulk_logreg",
                "fold": int(i),
                "donor": str(d),
                "true_label": str(y[te][mask][0]),
                "y_true": int(y[te][mask][0] == pos),
                "positive_label": str(pos),
                "n_cells": int(mask.sum()),
                "mean_prob": float(prob),
                "median_prob": float(prob),
            })
        rows.append({"model": "pseudobulk_logreg", "fold": i, "n_test_cells": int(len(te)),
                     "n_genes": len(genes), "train_donors": ",".join(tr_donors),
                     "test_donors": ",".join(te_donors), "positive_label": pos,
                     "auc": auc_binary(y[te], p_cell, pos)})
    return (rows, oof) if return_oof else rows
