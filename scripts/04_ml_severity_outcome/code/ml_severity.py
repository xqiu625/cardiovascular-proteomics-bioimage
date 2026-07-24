#!/usr/bin/env python
"""Stage 04 — cell-level PR/NPR classifier, patient-stratified GroupKFold (XGBoost + DNN)."""
from __future__ import annotations
import argparse, sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--label", default="condition")
    ap.add_argument("--n-splits", type=int, default=5)
    args = ap.parse_args()
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config, cell_features, xgb_group_cv, dnn_group_cv
    import anndata as ad
    import pandas as pd
    import numpy as np

    cfg = load_config(repo / args.config)
    droot = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not droot.is_absolute():
        droot = repo / droot
    resdir = Path(__file__).resolve().parents[1] / "results"
    resdir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(droot / "processed" / f"{args.dataset}.annotated.h5ad")
    X, y, groups = cell_features(adata, label=args.label)
    n_donors = len(set(groups)); classes = sorted(set(y))
    print(f"[Stage 04] {args.dataset}: {len(y)} cells, {n_donors} donors, label={args.label} {classes}")
    print(f"  *** CAVEAT: {n_donors} donors is small -> AUC CIs are wide; this is a methodology "
          f"demo. Real power needs the multi-dataset platelet atlas (A1). ***")

    rows = xgb_group_cv(X, y, groups, n_splits=args.n_splits) \
         + dnn_group_cv(X, y, groups, n_splits=args.n_splits)
    df = pd.DataFrame(rows)
    df.to_csv(resdir / f"{args.dataset}_cv_auc.csv", index=False)

    summ = (df.groupby("model")["auc"]
              .agg(mean="mean", sd="std", n_folds="count").reset_index())
    summ.to_csv(resdir / f"{args.dataset}_auc_summary.csv", index=False)
    print("  per-fold AUC:"); print(df.to_string(index=False))
    print("  summary (patient-stratified GroupKFold, unseen-donor AUC):")
    print(summ.round(3).to_string(index=False))
    print(f"  wrote {resdir}/{args.dataset}_cv_auc.csv + _auc_summary.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
