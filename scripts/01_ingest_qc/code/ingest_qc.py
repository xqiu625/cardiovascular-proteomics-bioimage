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
    results_csv = Path(__file__).resolve().parents[1] / "results" / "qc_summary.csv"

    print(f"[Stage 01] dataset={args.dataset} config={args.config}")
    print(f"           QC params: {cfg.get('qc', {})}")
    print(f"           interim out: {interim}")
    if args.dry_run:
        print("           --dry-run: not loading data.")
        return 0

    cfg.setdefault("paths", {})["data_root"] = str(interim.parent)
    out_h5ad = interim / f"{args.dataset}.qc.h5ad"
    results_csv = results_csv.with_name(f"{args.dataset}_qc_summary.csv")
    inputs = sorted((interim.parent / "raw" / "GSE269269").glob("*.gz"))
    from platelet_cv.outputs import publish_run
    with publish_run([out_h5ad, results_csv], cfg, inputs,
                     out_h5ad.with_suffix(".manifest.json")) as staged:
        adata, summary = run_qc(load_raw(args.dataset, cfg), cfg)
        adata.write_h5ad(staged[out_h5ad])
        pd.DataFrame([{ "dataset": args.dataset, **summary, "out": str(out_h5ad)}]).to_csv(
            staged[results_csv], index=False)
    print(f"           wrote {out_h5ad}  summary={summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
