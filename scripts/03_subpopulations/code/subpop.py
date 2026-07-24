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

    adata = ad.read_h5ad(droot / "processed" / f"{args.dataset}.integrated.h5ad")
    print(f"[Stage 03] {args.dataset}: {adata.n_obs} cells")
    adata = cluster(adata, cfg)
    n_clusters = adata.obs["subpop"].nunique()
    print(f"  leiden subpopulations: {n_clusters}")
    markers = rank_markers(adata, "subpop")
    markers.to_csv(resdir / f"{args.dataset}_markers.csv", index=False)
    comp = composition_table(adata.obs["subpop"], adata.obs["condition"])
    comp.to_csv(resdir / f"{args.dataset}_composition.csv")
    out = droot / "processed" / f"{args.dataset}.annotated.h5ad"
    adata.write_h5ad(out)
    print("  composition (condition x subpop fraction):")
    print(comp.round(3).to_string())
    print(f"  wrote markers/composition CSVs + {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
