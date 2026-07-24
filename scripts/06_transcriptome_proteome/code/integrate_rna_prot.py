#!/usr/bin/env python
"""Stage 06 — platelet pseudobulk transcriptome vs proteome concordance (A3)."""
from __future__ import annotations
import argparse, sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--proteome-csv", required=True, help="Stage 05 gene->abundance CSV")
    args = ap.parse_args()
    repo = Path(__file__).resolve().parents[3]
    sys.path.insert(0, str(repo / "src"))
    from platelet_cv import load_config, pseudobulk_transcriptome, rna_protein_concordance
    import anndata as ad
    import pandas as pd

    cfg = load_config(repo / args.config)
    droot = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not droot.is_absolute():
        droot = repo / droot
    resdir = Path(__file__).resolve().parents[1] / "results"
    resdir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(droot / "processed" / f"{args.dataset}.integrated.h5ad")
    rna = pseudobulk_transcriptome(adata)
    prot = pd.read_csv(args.proteome_csv, index_col=0).iloc[:, 0]
    merged, stats = rna_protein_concordance(rna, prot)
    merged.to_csv(resdir / f"{args.dataset}_rna_protein.csv")
    pd.DataFrame([stats]).to_csv(resdir / f"{args.dataset}_concordance_stats.csv", index=False)
    print(f"[Stage 06] {args.dataset}: RNA-protein concordance on {stats['n_genes']} shared genes")
    print(f"  Spearman r = {stats.get('spearman_r'):.3f} | Pearson r = {stats.get('pearson_r'):.3f}")
    print(f"  wrote {resdir}/{args.dataset}_rna_protein.csv + _concordance_stats.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
