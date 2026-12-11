#!/usr/bin/env python
"""Stage 03 — leiden subpopulations + markers + condition composition."""
from __future__ import annotations
import argparse, sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--dataset", required=True)
    args = ap.parse_args()
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config, cluster, rank_markers, composition_table
    import anndata as ad

    cfg = load_config(repo / args.config)
    droot = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not droot.is_absolute():
        droot = repo / droot
    resdir = Path(__file__).resolve().parents[1] / "results"
    resdir.mkdir(parents=True, exist_ok=True)

    source = droot / "processed" / f"{args.dataset}.integrated.h5ad"
    out = droot / "processed" / f"{args.dataset}.annotated.h5ad"
    marker_csv = resdir / f"{args.dataset}_markers.csv"
    comp_csv = resdir / f"{args.dataset}_composition.csv"
    from platelet_cv.outputs import publish_run, verify_manifest
    with publish_run([out, marker_csv, comp_csv], cfg, [source, source.with_suffix(".manifest.json")],
                     resdir / f"{args.dataset}.manifest.json") as staged:
        verify_manifest(source.with_suffix(".manifest.json"), required_output=source)
        adata = cluster(ad.read_h5ad(source), cfg)
        rank_markers(adata, "subpop").to_csv(staged[marker_csv], index=False)
        composition_table(adata.obs["subpop"], adata.obs["condition"]).to_csv(staged[comp_csv])
        adata.write_h5ad(staged[out])
    print(f"  wrote markers/composition CSVs + {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
