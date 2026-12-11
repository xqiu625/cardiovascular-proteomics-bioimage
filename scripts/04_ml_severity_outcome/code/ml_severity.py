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
    ap.add_argument("--pos-label", default=None, help="explicit positive class label")
    ap.add_argument("--n-splits", type=int)
    ap.add_argument("--models", default="xgboost,dnn,pseudobulk_logreg",
                    help="comma-separated subset of: xgboost,dnn,pseudobulk_logreg")
    args = ap.parse_args()
    selected_models = [m.strip() for m in args.models.split(",") if m.strip()]
    valid_models = {"xgboost", "dnn", "pseudobulk_logreg"}
    if not selected_models or not set(selected_models).issubset(valid_models):
        raise ValueError(f"--models must be a non-empty subset of {sorted(valid_models)}")
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config, cell_features, xgb_group_cv, dnn_group_cv, auc_binary
    from platelet_cv.ml import pseudobulk_logreg_cv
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
    oof_csv = resdir / f"{args.dataset}_donor_oof.csv"
    summary_csv = resdir / f"{args.dataset}_auc_summary.csv"
    ml = cfg.get("ml", {})
    params = {"n_splits": ml.get("n_splits", 5) if args.n_splits is None else args.n_splits,
              "seed": cfg.get("random_seed", 42), "n_genes": ml.get("n_genes", 2000),
              "n_pcs": ml.get("n_pcs", 30), "min_cells": cfg.get("qc", {}).get("min_cells", 3)}
    with publish_run([cv_csv, oof_csv, summary_csv], cfg, [source, source.with_suffix(".manifest.json")],
                     resdir / f"{args.dataset}.manifest.json") as staged:
        verify_manifest(source.with_suffix(".manifest.json"), required_output=source)
        X, y, groups = cell_features(ad.read_h5ad(source), label=args.label)
        pos_label = args.pos_label
        if pos_label is None:
            pos_label = "plaque_rupture" if "plaque_rupture" in set(y) else sorted(set(y))[-1]
        print(f"[Stage 04] {len(y)} cells, {len(set(groups))} donors; PR/NPR AUC (pos={pos_label}, models={selected_models})")
        runners = {
            "xgboost": xgb_group_cv,
            "dnn": dnn_group_cv,
            "pseudobulk_logreg": pseudobulk_logreg_cv,
        }
        all_rows, all_oof = [], []
        for mname in selected_models:
            m_rows, m_oof = runners[mname](X, y, groups, pos_label=pos_label, return_oof=True, **params)
            all_rows.extend(m_rows)
            all_oof.extend(m_oof)
        df = pd.DataFrame(all_rows)
        oof_df = pd.DataFrame(all_oof)
        df.to_csv(staged[cv_csv], index=False)
        oof_df.to_csv(staged[oof_csv], index=False)
        summary = df.groupby("model")["auc"].agg(mean="mean", sd="std", n_folds="count").reset_index()
        donor_aucs = {
            m: auc_binary(g["true_label"].to_numpy(), g["mean_prob"].to_numpy(), pos_label)
            for m, g in oof_df.groupby("model")
        }
        summary["donor_oof_auc"] = summary["model"].map(donor_aucs)
        summary["positive_label"] = pos_label
        summary.to_csv(staged[summary_csv], index=False)
    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
