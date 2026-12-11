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
    valid = (np.asarray((counts[tr] > 0).sum(axis=0)).ravel() >= min_cells) & (variance > 0)
    genes = np.flatnonzero(valid)
    genes = genes[np.argsort(-variance[genes], kind="stable")[:n_genes]]
    components = min(n_pcs, len(tr) - 1, len(genes))
    if components < 1:
        raise ValueError("Insufficient training cells or variable genes")
    pca = PCA(n_components=components, svd_solver="full", random_state=seed)
    Xtr = pca.fit_transform(train[:, genes].toarray())
    Xte = pca.transform(test[:, genes].toarray())
    return Xtr, Xte, genes, pca


def xgb_group_cv(X, y, groups, n_splits=5, pos_label=None, seed=42, **feature_params):
    import xgboost as xgb
    y, groups = np.asarray(y), np.asarray(groups)
    pos = sorted(set(y))[-1] if pos_label is None else pos_label
    if pos not in set(y):
        raise ValueError("Positive label is absent")
    yb = (y == pos).astype(int)
    rows = []
    for i, (tr, te) in enumerate(donor_splits(y, groups, n_splits, seed)):
        Xtr, Xte, genes, _ = fold_features(X, tr, te, seed=seed, **feature_params)
        clf = xgb.XGBClassifier(n_estimators=200, max_depth=4, learning_rate=0.05,
                                subsample=0.8, colsample_bytree=0.8, eval_metric="logloss",
                                random_state=seed, n_jobs=1)
        clf.fit(Xtr, yb[tr])
        p = clf.predict_proba(Xte)[:, 1]
        rows.append({"model": "xgboost", "fold": i, "n_test_cells": int(len(te)),
                     "n_genes": len(genes), "train_donors": ",".join(sorted(set(groups[tr]))),
                     "test_donors": ",".join(sorted(set(groups[te]))), "positive_label": pos,
                     "auc": auc_binary(y[te], p, pos)})
    return rows


def dnn_group_cv(X, y, groups, n_splits=5, pos_label=None, seed=42, epochs=60, **feature_params):
    import torch
    from torch import nn
    from sklearn.preprocessing import StandardScaler
    y, groups = np.asarray(y), np.asarray(groups)
    pos = sorted(set(y))[-1] if pos_label is None else pos_label
    if pos not in set(y):
        raise ValueError("Positive label is absent")
    yb = (y == pos).astype("float32")
    rows = []
    for i, (tr, te) in enumerate(donor_splits(y, groups, n_splits, seed)):
        torch.manual_seed(seed + i)
        Xtr, Xte, genes, _ = fold_features(X, tr, te, seed=seed, **feature_params)
        scaler = StandardScaler().fit(Xtr)
        Xtr = torch.tensor(scaler.transform(Xtr), dtype=torch.float32)
        Xte = torch.tensor(scaler.transform(Xte), dtype=torch.float32)
        ytr = torch.tensor(yb[tr]).unsqueeze(1)
        net = nn.Sequential(nn.Linear(Xtr.shape[1], 64), nn.ReLU(), nn.Dropout(0.3),
                            nn.Linear(64, 32), nn.ReLU(), nn.Linear(32, 1))
        opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-4)
        lossf = nn.BCEWithLogitsLoss()
        net.train()
        for _ in range(epochs):
            opt.zero_grad()
            lossf(net(Xtr), ytr).backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            p = torch.sigmoid(net(Xte)).numpy().ravel()
        rows.append({"model": "dnn", "fold": i, "n_test_cells": int(len(te)),
                     "n_genes": len(genes), "train_donors": ",".join(sorted(set(groups[tr]))),
                     "test_donors": ",".join(sorted(set(groups[te]))), "positive_label": pos,
                     "auc": auc_binary(y[te], p, pos)})
    return rows
