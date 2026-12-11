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

    source = droot / "processed" / f"{args.dataset}.integrated.h5ad"
    merged_csv = resdir / f"{args.dataset}_rna_protein.csv"
    stats_csv = resdir / f"{args.dataset}_concordance_stats.csv"
    from platelet_cv.outputs import publish_run, verify_manifest
    with publish_run([merged_csv, stats_csv], cfg, [source, source.with_suffix(".manifest.json"), args.proteome_csv, Path(args.proteome_csv).with_suffix(".manifest.json")],
                     resdir / f"{args.dataset}.manifest.json") as staged:
        verify_manifest(source.with_suffix(".manifest.json"), required_output=source)
        verify_manifest(Path(args.proteome_csv).with_suffix(".manifest.json"), required_output=args.proteome_csv)
        adata = ad.read_h5ad(source)
        rna = pseudobulk_transcriptome(adata)
        prot = pd.read_csv(args.proteome_csv, index_col=0).iloc[:, 0]
        merged, stats = rna_protein_concordance(rna, prot)
        if "sample" in adata.obs:
            rna_donor = pseudobulk_transcriptome(adata, donor_key="sample")
            _, donor_stats = rna_protein_concordance(rna_donor, prot)
            stats["donor_balanced_spearman_r"] = donor_stats["spearman_r"]
            stats["donor_balanced_pearson_r"] = donor_stats["pearson_r"]
        merged.to_csv(staged[merged_csv])
        pd.DataFrame([stats]).to_csv(staged[stats_csv], index=False)
    print(f"[Stage 06] {args.dataset}: RNA-protein concordance on {stats['n_genes']} shared genes")
    print(f"  Spearman r = {stats.get('spearman_r'):.3f} | Pearson r = {stats.get('pearson_r'):.3f}")
    print(f"  wrote {resdir}/{args.dataset}_rna_protein.csv + _concordance_stats.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
