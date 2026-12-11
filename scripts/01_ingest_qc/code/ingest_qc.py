#!/usr/bin/env python
"""Stage 01 — ingest platelet scRNA-seq + QC + platelet-identity gating.

Reads raw per-dataset AnnData, applies src.platelet_cv.qc.run_qc, writes a QC'd
AnnData to data/interim/, and writes a per-dataset QC summary and completion manifest.

Usage:
  python scripts/01_ingest_qc/code/ingest_qc.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269

"""
from __future__ import annotations
import argparse
import pandas as pd
import sys
from pathlib import Path


def load_raw(dataset_id: str, cfg: dict):
    """Return a raw AnnData for `dataset_id`."""
    from pathlib import Path
    data_root = Path(cfg.get("paths", {}).get("data_root", "data"))
    if dataset_id in ("SC-MI-GSE269269", "GSE269269"):
        from platelet_cv.io import read_gse269269
        return read_gse269269(data_root / "raw" / "GSE269269")
    raise NotImplementedError(
        f"load_raw('{dataset_id}') has no loader yet. Add one once the dataset is verified in "
        f"docs/data_contracts.md."
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--dataset", required=True, help="dataset ID from docs/data_contracts.md")
    ap.add_argument("--dry-run", action="store_true", help="print plan; do not load data")
    args = ap.parse_args()

    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config, run_qc  # noqa: E402

    cfg = load_config(repo / args.config)
    interim = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not interim.is_absolute():
        interim = repo / interim
    interim = interim / "interim"
    resdir = Path(__file__).resolve().parents[1] / "results"

    print(f"[Stage 01] dataset={args.dataset} config={args.config}")
    print(f"           QC params: {cfg.get('qc', {})}")
    print(f"           interim out: {interim}")
    if args.dry_run:
        print("           --dry-run: not loading data.")
        return 0

    cfg.setdefault("paths", {})["data_root"] = str(interim.parent)
    out_h5ad = interim / f"{args.dataset}.qc.h5ad"
    results_csv = resdir / f"{args.dataset}_qc_summary.csv"
    donor_csv = resdir / f"{args.dataset}_donor_qc.csv"
    diag_csv = resdir / f"{args.dataset}_gating_sample.csv"
    from platelet_cv.io import raw_input_files
    from platelet_cv.outputs import publish_run
    inputs = raw_input_files(args.dataset, interim.parent)
    with publish_run([out_h5ad, results_csv, donor_csv, diag_csv], cfg, inputs,
                     out_h5ad.with_suffix(".manifest.json")) as staged:
        adata, summary, diagnostics = run_qc(load_raw(args.dataset, cfg), cfg)
        adata.write_h5ad(staged[out_h5ad])
        pd.DataFrame([{"dataset": args.dataset, **summary, "out": out_h5ad.name}]).to_csv(
            staged[results_csv], index=False)
        if "sample" in diagnostics.columns:
            donor_df = diagnostics.groupby(["sample", "condition"], observed=True).agg(
                n_after_qc=("passed_platelet_gate", "size"),
                n_platelet_gated=("passed_platelet_gate", "sum"),
                platelet_fraction=("passed_platelet_gate", "mean"),
                median_platelet_score=("platelet_score", "median"),
                median_non_platelet_max=("non_platelet_max", "median"),
            ).reset_index()
        else:
            donor_df = pd.DataFrame([summary])
        donor_df.to_csv(staged[donor_csv], index=False)
        # Save all gated cells + a deterministic 4,000-cell background sample for QC scatter diagnostics
        gated_diag = diagnostics[diagnostics["passed_platelet_gate"]]
        bg_diag = diagnostics[~diagnostics["passed_platelet_gate"]]
        bg_sub = bg_diag.sample(n=min(4000, len(bg_diag)), random_state=cfg.get("random_seed", 42))
        pd.concat([gated_diag, bg_sub], ignore_index=False).to_csv(staged[diag_csv], index=False)
    print(f"           wrote {out_h5ad}  summary={summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
