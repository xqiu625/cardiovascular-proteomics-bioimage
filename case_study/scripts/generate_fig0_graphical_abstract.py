#!/usr/bin/env python
"""Overview of descriptive results and the corrected analysis design."""
from pathlib import Path
import argparse
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from platelet_cv import load_config, rna_protein_concordance
from platelet_cv.outputs import publish_run


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()
    cfg = load_config(ROOT / args.config)
    if args.overwrite:
        cfg.setdefault("outputs", {})["overwrite"] = True
    rp_file = ROOT / "scripts/06_transcriptome_proteome/results/SC-MI-GSE269269_rna_protein.csv"
    comp_file = ROOT / "scripts/08_spatial_imaging/results/SP-XENIUM-CAROTID_Panel1_condition_composition.csv"
    out = ROOT / "case_study/figures"
    png, pdf = out / "fig0_graphical_abstract.png", out / "fig0_graphical_abstract.pdf"
    with publish_run([png, pdf], cfg, [rp_file, comp_file], out / "overview.manifest.json") as staged:
        rp = pd.read_csv(rp_file)
        _, stats = rna_protein_concordance(rp.rna, rp.protein)
        comp = pd.read_csv(comp_file, index_col=0)
        plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
        fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
        fig.suptitle("Exploratory cardiovascular transcriptome, proteome and spatial analysis", fontsize=17)
        ax = axes[0, 0]
        ax.hexbin(rp.rna, rp.protein, gridsize=45, bins="log", cmap="viridis", mincnt=1)
        ax.set(xlabel="Mean log1p-normalized RNA expression", ylabel="ln(1 + protein ppm)",
               title=f"A  Unmatched RNA–protein concordance\n{len(rp):,} genes · Spearman ρ={stats['spearman_r']:.3f}")
        ax = axes[0, 1]
        (comp[["Macrophage", "VSMC"]].T * 100).plot.bar(ax=ax, color=["#4C72B0", "#C44E52"], rot=0)
        ax.set(ylabel="% of pooled cells", title="B  Descriptive Panel1 composition")
        for ax in axes[1]:
            ax.axis("off")
        axes[1, 0].text(0, .95, "C  Analysis design", fontsize=14, weight="bold", va="top")
        axes[1, 0].text(0, .78,
            "PR/NPR classification: split donors first\nTraining-only gene selection and PCA\nCell-level AUC; no clinical outcome claim\n\nSpatial graph and permutations respect sections\nType-normalized L − r with random-label envelope\nPooled Δz remains descriptive", va="top", linespacing=1.8)
        axes[1, 1].text(0, .95, "D  Evidence limits", fontsize=14, weight="bold", va="top")
        axes[1, 1].text(0, .78,
            "Retained tables: arithmetic rechecked\nOriginal raw-run provenance remains incomplete\nCorrected ML/spatial cohort reruns pending\n\nTwo panels: adjacent sections, 111 shared genes\nCell labels and pathology regions supplied by authors\nNo independent cohort or clinical validation", va="top", linespacing=1.8)
        fig.savefig(staged[png], dpi=160)
        fig.savefig(staged[pdf])
        plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
