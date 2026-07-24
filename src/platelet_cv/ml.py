"""Stage 04 — leakage-aware severity/outcome modeling from platelet structure.

Cell-level classifier with PATIENT-STRATIFIED GroupKFold (group=donor/sample) so the
metric measures generalization to unseen donors, not donor memorization (the confound).
Mirrors the scfm-benchmark methodology. xgboost/torch imported lazily.
"""
from __future__ import annotations
import numpy as np


def auc_binary(y_true, y_score, pos_label) -> float:
    from sklearn.metrics import roc_auc_score
    yb = (np.asarray(y_true) == pos_label).astype(int)
    if yb.min() == yb.max():
        return float("nan")
    return float(roc_auc_score(yb, np.asarray(y_score)))


def cell_features(adata, rep: str = "X_pca_harmony", label: str = "condition",
                  group: str = "sample"):
    if rep not in adata.obsm:
        rep = "X_pca"
    X = np.asarray(adata.obsm[rep], dtype=float)
    y = np.asarray(adata.obs[label].astype(str))
    groups = np.asarray(adata.obs[group].astype(str))
    return X, y, groups


def xgb_group_cv(X, y, groups, n_splits: int = 5, pos_label=None, seed: int = 42):
    from sklearn.model_selection import StratifiedGroupKFold
    import xgboost as xgb
    classes = sorted(set(y)); pos = pos_label or classes[-1]
    yb = (y == pos).astype(int)
    skf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    rows = []
    for i, (tr, te) in enumerate(skf.split(X, yb, groups)):
        clf = xgb.XGBClassifier(n_estimators=200, max_depth=4, learning_rate=0.05,
                                subsample=0.8, colsample_bytree=0.8, eval_metric="logloss",
                                random_state=seed, n_jobs=8)
        clf.fit(X[tr], yb[tr])
        p = clf.predict_proba(X[te])[:, 1]
        rows.append({"model": "xgboost", "fold": i, "n_test_cells": int(len(te)),
                     "test_donors": ",".join(sorted(set(groups[te]))),
                     "auc": auc_binary(y[te], p, pos)})
    return rows


def dnn_group_cv(X, y, groups, n_splits: int = 5, pos_label=None, seed: int = 42, epochs: int = 60):
    import torch, torch.nn as nn
    from sklearn.model_selection import StratifiedGroupKFold
    from sklearn.preprocessing import StandardScaler
    classes = sorted(set(y)); pos = pos_label or classes[-1]
    yb = (y == pos).astype("float32")
    torch.manual_seed(seed)
    skf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    rows = []
    for i, (tr, te) in enumerate(skf.split(X, yb.astype(int), groups)):
        sc = StandardScaler().fit(X[tr])
        Xtr = torch.tensor(sc.transform(X[tr]), dtype=torch.float32)
        Xte = torch.tensor(sc.transform(X[te]), dtype=torch.float32)
        ytr = torch.tensor(yb[tr]).unsqueeze(1)
        net = nn.Sequential(nn.Linear(X.shape[1], 64), nn.ReLU(), nn.Dropout(0.3),
                            nn.Linear(64, 32), nn.ReLU(), nn.Linear(32, 1))
        opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-4)
        lossf = nn.BCEWithLogitsLoss()
        net.train()
        for _ in range(epochs):
            opt.zero_grad(); lossf(net(Xtr), ytr).backward(); opt.step()
        net.eval()
        with torch.no_grad():
            p = torch.sigmoid(net(Xte)).numpy().ravel()
        rows.append({"model": "dnn", "fold": i, "n_test_cells": int(len(te)),
                     "test_donors": ",".join(sorted(set(groups[te]))),
                     "auc": auc_binary(y[te], p, pos)})
    return rows
