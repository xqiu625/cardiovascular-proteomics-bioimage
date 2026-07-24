#!/usr/bin/env python
"""Stage 08 (A5) - Xenium carotid atherosclerosis spatial analysis.

Per-section spatial graphs (squidpy, library_key=section) -> cell-type neighborhood
enrichment contrasted across a grouping column (default lesion condition; also
symptomatic status) + Ripley's L + composition. Data: Zenodo 17526248 (Baysor cells).
Coordinates are pixels; true microns = pixel * 0.2125 (Xenium pixel size); the
dataset's own x_um/y_um columns are erroneous (Zenodo note), so we recompute.
"""
from __future__ import annotations
import argparse, glob, sys
from pathlib import Path

PIXEL_UM = 0.2125  # Xenium pixel size in micrometers


def load_spatial(dataset_id: str, cfg: dict, panel: str):
    import anndata as ad
    import numpy as np
    droot = Path(cfg.get("paths", {}).get("data_root", "data"))
    raw = {"SP-XENIUM-CAROTID": droot / "raw" / "xenium_carotid"}.get(dataset_id)
    if raw is None:
        raise NotImplementedError(f"no loader for '{dataset_id}' (see docs/data_contracts.md)")
    files = sorted(glob.glob(str(raw / "**" / f"{panel}*final_data.h5ad"), recursive=True))
    if not files:
        raise FileNotFoundError(f"no {panel} h5ad under {raw}")
    a = ad.read_h5ad(files[0])
    a.obsm["spatial"] = np.c_[a.obs["x_pixel"].to_numpy(), a.obs["y_pixel"].to_numpy()] * PIXEL_UM
    a.obs["cell_type"] = a.obs["final_high_level_celltype"].astype("category")
    a.obs["original_sample"] = a.obs["original_sample"].astype("category")
    return a


def nhood_zscore(adata, sq, cluster_key="cell_type", lib="original_sample"):
    import pandas as pd
    a = adata.copy()
    a.obs[cluster_key] = a.obs[cluster_key].cat.remove_unused_categories()
    sq.gr.spatial_neighbors(a, library_key=lib, coord_type="generic", delaunay=True)
    sq.gr.nhood_enrichment(a, cluster_key=cluster_key, seed=0, show_progress_bar=False)
    cats = list(a.obs[cluster_key].cat.categories)
    z = a.uns[f"{cluster_key}_nhood_enrichment"]["zscore"]
    return pd.DataFrame(z, index=cats, columns=cats)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--dataset", default="SP-XENIUM-CAROTID")
    ap.add_argument("--panel", default="Panel1")
    ap.add_argument("--group-col", default="condition")
    ap.add_argument("--restrict", default="", help="col=value subset before contrast, e.g. condition=Plaque")
    ap.add_argument("--pair", default="", help="A,B to fix delta = B - A; else auto (2 levels)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config
    cfg = load_config(repo / args.config)
    print(f"[Stage 08 / A5] {args.dataset} panel={args.panel} group={args.group_col} restrict={args.restrict or 'none'}")
    if args.dry_run:
        print("  --dry-run: skipping load/compute."); return 0

    import squidpy as sq
    import pandas as pd
    resdir = Path(__file__).resolve().parents[1] / "results"
    resdir.mkdir(parents=True, exist_ok=True)

    adata = load_spatial(args.dataset, cfg, args.panel)
    tag = f"{args.dataset}_{args.panel}"
    if args.restrict:
        rc, rv = args.restrict.split("=", 1)
        adata = adata[adata.obs[rc].astype(str) == rv].copy()
        tag += f"_in_{rv}"
    gc = args.group_col
    tag += f"_{gc}"
    print(f"  cells={adata.n_obs} genes={adata.n_vars} sections={adata.obs['original_sample'].nunique()}"
          f" celltypes={adata.obs['cell_type'].nunique()} groups={sorted(adata.obs[gc].astype(str).unique())}")

    comp = pd.crosstab(adata.obs[gc], adata.obs["cell_type"], normalize="index")
    comp.to_csv(resdir / f"{tag}_composition.csv")
    print("  composition by group:\n" + comp.round(3).to_string())

    levels = args.pair.split(",") if args.pair else sorted(adata.obs[gc].astype(str).unique())
    zs = {}
    for scope in ["ALL"] + levels:
        sub = adata if scope == "ALL" else adata[adata.obs[gc].astype(str) == scope].copy()
        if sub.obs["original_sample"].nunique() < 1 or sub.obs["cell_type"].nunique() < 2:
            print(f"  [{scope}] skipped (insufficient groups)"); continue
        z = nhood_zscore(sub, sq)
        z.to_csv(resdir / f"{tag}_nhood_z_{scope}.csv")
        zs[scope] = z
        print(f"  [{scope}] neighborhood-enrichment z-score written ({sub.n_obs} cells)")

    if len(levels) == 2 and all(l in zs for l in levels):
        a0, a1 = levels
        shared = [c for c in zs[a1].columns if c in zs[a0].columns]
        d = zs[a1].loc[shared, shared] - zs[a0].loc[shared, shared]
        d.to_csv(resdir / f"{tag}_nhood_delta_{a1}_minus_{a0}.csv")
        pairs = []
        for i, c1 in enumerate(shared):
            for c2 in shared[i:]:
                pairs.append((f"{c1}--{c2}", float(d.loc[c1, c2])))
        pairs.sort(key=lambda x: x[1])
        print(f"  neighborhood shift ({a1} - {a0}):")
        print(f"    most {a0}-enriched: " + ", ".join(f"{p}={v:+.1f}" for p, v in pairs[:4]))
        print(f"    most {a1}-enriched: " + ", ".join(f"{p}={v:+.1f}" for p, v in pairs[-4:][::-1]))

    # Ripley's L on the largest single section (single coordinate frame)
    top = adata.obs["original_sample"].value_counts().idxmax()
    sec = adata[adata.obs["original_sample"] == top].copy()
    sec.obs["cell_type"] = sec.obs["cell_type"].cat.remove_unused_categories()
    sq.gr.ripley(sec, cluster_key="cell_type", mode="L")
    sec.uns["cell_type_ripley_L"]["L_stat"].to_csv(resdir / f"{tag}_ripleyL_{top}.csv", index=False)
    print(f"  Ripley's L on section {top} (n={sec.n_obs}) written")
    print("  done.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
