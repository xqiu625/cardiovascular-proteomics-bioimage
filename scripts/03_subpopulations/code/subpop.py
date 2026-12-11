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
    umap_csv = resdir / f"{args.dataset}_umap.csv"
    purity_csv = resdir / f"{args.dataset}_purity_markers.csv"
    from platelet_cv.outputs import publish_run, verify_manifest
    import numpy as np
    import pandas as pd
    with publish_run([out, marker_csv, comp_csv, umap_csv, purity_csv], cfg,
                     [source, source.with_suffix(".manifest.json")],
                     resdir / f"{args.dataset}.manifest.json") as staged:
        verify_manifest(source.with_suffix(".manifest.json"), required_output=source)
        adata = cluster(ad.read_h5ad(source), cfg)
        rank_markers(adata, "subpop").to_csv(staged[marker_csv], index=False)
        composition_table(adata.obs["subpop"], adata.obs["condition"]).to_csv(staged[comp_csv])
        umap_df = pd.DataFrame({
            "umap_1": adata.obsm["X_umap"][:, 0],
            "umap_2": adata.obsm["X_umap"][:, 1],
            "subpop": adata.obs["subpop"].astype(str).to_numpy(),
            "condition": adata.obs["condition"].astype(str).to_numpy(),
            "sample": adata.obs["sample"].astype(str).to_numpy(),
        })
        umap_df.to_csv(staged[umap_csv], index=False)
        panel_genes = ["PPBP", "PF4", "GP9", "ITGA2B", "TUBB1", "NRGN", "CCL5", "TMSB4X",
                       "PTPRC", "LYZ", "S100A9", "CD79A", "CD3E", "NKG7", "HBB"]
        present = [g for g in panel_genes if g in adata.var_names]
        prows = []
        for cl, idx in adata.obs.groupby("subpop", observed=True).indices.items():
            sub = adata[idx, present].X
            arr = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
            for j, g in enumerate(present):
                col = arr[:, j]
                prows.append({"cluster": str(cl), "gene": g, "n_cells": int(len(idx)),
                              "mean_expr": float(col.mean()), "frac_expr": float((col > 0).mean())})
        pd.DataFrame(prows).to_csv(staged[purity_csv], index=False)
        adata.write_h5ad(staged[out])
    print(f"  wrote markers/composition/umap/purity CSVs + {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
