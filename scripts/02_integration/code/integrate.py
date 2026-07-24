#!/usr/bin/env python
"""Stage 02 — integrate a QC'd AnnData (normalize/HVG/PCA/harmony/UMAP)."""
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
    from platelet_cv import load_config, integrate
    import anndata as ad

    cfg = load_config(repo / args.config)
    droot = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not droot.is_absolute():
        droot = repo / droot
    adata = ad.read_h5ad(droot / "interim" / f"{args.dataset}.qc.h5ad")
    print(f"[Stage 02] {args.dataset}: {adata.n_obs} cells x {adata.n_vars} genes")
    adata = integrate(adata, cfg)
    out = droot / "processed" / f"{args.dataset}.integrated.h5ad"
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out)
    print(f"  integration={adata.uns['integration']}  wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
