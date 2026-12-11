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
    source = droot / "interim" / f"{args.dataset}.qc.h5ad"
    out = droot / "processed" / f"{args.dataset}.integrated.h5ad"
    from platelet_cv.outputs import publish_run, verify_manifest
    with publish_run([out], cfg, [source, source.with_suffix(".manifest.json")], out.with_suffix(".manifest.json")) as staged:
        verify_manifest(source.with_suffix(".manifest.json"), required_output=source)
        adata = integrate(ad.read_h5ad(source), cfg)
        adata.write_h5ad(staged[out])
    print(f"  integration={adata.uns['integration']}  wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
