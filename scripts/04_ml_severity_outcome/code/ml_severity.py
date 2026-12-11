#!/usr/bin/env python
"""Stage 04 — cell-level PR/NPR classifier, donor-stratified cross-validation (XGBoost + DNN)."""
from __future__ import annotations
import argparse, sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--label", default="condition")
    ap.add_argument("--n-splits", type=int)
    args = ap.parse_args()
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config, cell_features, xgb_group_cv, dnn_group_cv
    import anndata as ad
    import pandas as pd
    from platelet_cv.outputs import publish_run, verify_manifest

    cfg = load_config(repo / args.config)
    droot = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not droot.is_absolute():
        droot = repo / droot
    resdir = Path(__file__).resolve().parents[1] / "results"
    resdir.mkdir(parents=True, exist_ok=True)

    source = droot / "interim" / f"{args.dataset}.qc.h5ad"
    cv_csv = resdir / f"{args.dataset}_cv_auc.csv"
    summary_csv = resdir / f"{args.dataset}_auc_summary.csv"
    ml = cfg.get("ml", {})
    params = {"n_splits": ml.get("n_splits", 5) if args.n_splits is None else args.n_splits,
              "seed": cfg.get("random_seed", 42), "n_genes": ml.get("n_genes", 2000),
              "n_pcs": ml.get("n_pcs", 30), "min_cells": cfg.get("qc", {}).get("min_cells", 3)}
    with publish_run([cv_csv, summary_csv], cfg, [source, source.with_suffix(".manifest.json")],
                     resdir / f"{args.dataset}.manifest.json") as staged:
        verify_manifest(source.with_suffix(".manifest.json"), required_output=source)
        X, y, groups = cell_features(ad.read_h5ad(source), label=args.label)
        print(f"[Stage 04] {len(y)} cells, {len(set(groups))} donors; cell-level PR/NPR AUC")
        rows = xgb_group_cv(X, y, groups, **params) + dnn_group_cv(X, y, groups, **params)
        df = pd.DataFrame(rows)
        df.to_csv(staged[cv_csv], index=False)
        summary = df.groupby("model")["auc"].agg(mean="mean", sd="std", n_folds="count").reset_index()
        summary.to_csv(staged[summary_csv], index=False)
    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
