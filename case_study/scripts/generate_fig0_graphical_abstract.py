#!/usr/bin/env python
"""Generate publication-grade graphical abstract combining workflow architecture and key plots."""
from __future__ import annotations
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from platelet_cv import load_config, rna_protein_concordance
from platelet_cv.outputs import publish_run

CT_ORDER = [
    "VSMC", "Macrophage", "Inflammatory_mixed_cell", "Endothelial",
    "CD8_Teff-cell", "Neutrophil", "Mast-cell", "Plasma-cell",
]
CT_COLORS = dict(zip(CT_ORDER, [
    "#4C72B0", "#C44E52", "#DD8452", "#55A868", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C"
]))


def _draw_box(ax, x, y, w, h, title, body, fc, ec, title_color="#111111"):
    patch = FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.015,rounding_size=0.025",
        facecolor=fc, edgecolor=ec, linewidth=1.4, transform=ax.transAxes
    )
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h - 0.055, title, transform=ax.transAxes,
            ha="center", va="top", fontsize=9.6, fontweight="bold", color=title_color)
    ax.text(x + w / 2, y + h / 2 - 0.05, body, transform=ax.transAxes,
            ha="center", va="center", fontsize=8.2, color="#2D3748", linespacing=1.35)


def _arrow(ax, x0, y0, x1, y1, color="#4A5568"):
    ax.annotate(
        "", xy=(x1, y1), xytext=(x0, y0), xycoords=ax.transAxes, textcoords=ax.transAxes,
        arrowprops=dict(arrowstyle="-|>,head_length=0.6,head_width=0.35", lw=1.4, color=color)
    )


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
    sec_file = ROOT / "scripts/08_spatial_imaging/results/SP-XENIUM-CAROTID_Panel1_condition_composition_by_section.csv"
    subreg_file = ROOT / "scripts/08_spatial_imaging/results/SP-XENIUM-CAROTID_Panel1_composition_by_subregion.csv"
    qc_file = ROOT / "scripts/01_ingest_qc/results/SC-MI-GSE269269_qc_summary.csv"
    out = ROOT / "case_study/figures"
    png, pdf = out / "fig0_graphical_abstract.png", out / "fig0_graphical_abstract.pdf"

    inputs = [rp_file, comp_file, subreg_file]
    for opt in (sec_file, qc_file):
        if opt.exists():
            inputs.append(opt)

    with publish_run([png, pdf], cfg, inputs, out / "overview.manifest.json") as staged:
        rp = pd.read_csv(rp_file, index_col=0)
        _, stats = rna_protein_concordance(rp["rna"], rp["protein"])
        comp = pd.read_csv(comp_file, index_col=0)
        subreg = pd.read_csv(subreg_file, index_col=0)
        n_gated_txt = "1,177 pure platelets"
        if qc_file.exists():
            qdf = pd.read_csv(qc_file).iloc[0]
            n_gated_txt = f"{int(qdf['n_platelet_gated']):,} pure platelets"

        plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
        fig = plt.figure(figsize=(14.2, 8.6), facecolor="white")
        gs = fig.add_gridspec(2, 3, height_ratios=[1.12, 1.0], hspace=0.34, wspace=0.28,
                              left=0.05, right=0.97, top=0.91, bottom=0.08)

        fig.suptitle("Cardiovascular Multi-Omics & Spatial Bioimage Analysis Framework",
                     fontsize=16.5, fontweight="bold", color="#111827", y=0.968)

        # Top banner: visual dual-arm architecture diagram
        ax_top = fig.add_subplot(gs[0, :])
        ax_top.axis("off")

        # Arm 1 container
        ax_top.add_patch(FancyBboxPatch(
            (0.0, 0.54), 1.0, 0.44, boxstyle="round,pad=0.01,rounding_size=0.02",
            facecolor="#F0F5FA", edgecolor="#93B4D8", lw=1.2, transform=ax_top.transAxes
        ))
        ax_top.text(0.012, 0.945, "ARM 1 · Platelet Transcriptome & Reference Proteome (Acute MI PBMC Cohort)",
                    transform=ax_top.transAxes, fontsize=9.8, fontweight="bold", color="#1E40AF", va="top")

        _draw_box(ax_top, 0.015, 0.585, 0.21, 0.29, "1. Raw 10x + PaxDb",
                  "GSE269269 (95.6k cells)\n5 PR vs 5 NPR donors\n+ PaxDb proteome (7,931)",
                  "#FFFFFF", "#60A5FA", "#1E3A8A")
        _draw_box(ax_top, 0.265, 0.585, 0.21, 0.29, "2. Per-Cell Platelet Gate",
                  f"log1p(CP10K) v3 gate\nmax non-platelet filter\n→ {n_gated_txt}",
                  "#FFFFFF", "#60A5FA", "#1E3A8A")
        _draw_box(ax_top, 0.515, 0.585, 0.22, 0.29, "3A. Subpops & Proteome",
                  f"Harmony + Leiden (C0–C6)\nUnmatched concordance\n{stats['n_genes']:,} genes · ρ={stats['spearman_r']:.3f}",
                  "#FFFFFF", "#3B82F6", "#1E3A8A")
        _draw_box(ax_top, 0.77, 0.585, 0.215, 0.29, "3B. Leakage-Free ML",
                  "Reads Stage 01 raw counts\nIn-fold HVG/PCA (donor CV)\nNull PR/NPR separation (n=10)",
                  "#FFFFFF", "#3B82F6", "#1E3A8A")
        _arrow(ax_top, 0.228, 0.73, 0.262, 0.73, "#2563EB")
        _arrow(ax_top, 0.478, 0.73, 0.512, 0.73, "#2563EB")
        # Route Stage 01 -> Stage 04 anti-leakage bypass cleanly below Box 3A
        ax_top.annotate(
            "", xy=(0.875, 0.580), xytext=(0.37, 0.580),
            xycoords=ax_top.transAxes, textcoords=ax_top.transAxes,
            arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.32",
                            lw=1.35, color="#1D4ED8", linestyle="--",
                            connectionstyle="arc3,rad=0.085")
        )
        ax_top.text(0.62, 0.548, "raw QC counts bypass (anti-leakage)", transform=ax_top.transAxes,
                    ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#1D4ED8",
                    bbox=dict(boxstyle="round,pad=0.12", fc="#F0F5FA", ec="none"))

        # Arm 2 container
        ax_top.add_patch(FancyBboxPatch(
            (0.0, 0.06), 1.0, 0.44, boxstyle="round,pad=0.01,rounding_size=0.02",
            facecolor="#FDF2F2", edgecolor="#E6A1A4", lw=1.2, transform=ax_top.transAxes
        ))
        ax_top.text(0.012, 0.465, "ARM 2 · Human Carotid Atherosclerosis Spatial Bioimaging (Independent Tissue Cohort)",
                    transform=ax_top.transAxes, fontsize=9.8, fontweight="bold", color="#991B1B", va="top")

        _draw_box(ax_top, 0.015, 0.105, 0.21, 0.29, "1. Xenium Carotid Atlas",
                  "Zenodo 17526248 (CC-BY)\n2 adjacent panels · 16 sections\n4 paired Ctrl/Plq + 8 Plq pts",
                  "#FFFFFF", "#F87171", "#991B1B")
        _draw_box(ax_top, 0.265, 0.105, 0.21, 0.29, "2. Calibration & Histology",
                  "Centroid ×0.2125 µm/px\nAuthor cell types & pathology\npolygons (Lumen/FC/NC/Media)",
                  "#FFFFFF", "#F87171", "#991B1B")
        _draw_box(ax_top, 0.515, 0.105, 0.22, 0.29, "3A. Section-Restricted Stats",
                  "Delaunay + within-section perms\nSize-invariant log₂(O/E) & paired\npatient summaries + BH-FDR",
                  "#FFFFFF", "#DC2626", "#991B1B")
        _draw_box(ax_top, 0.77, 0.105, 0.215, 0.29, "3B. Point-Pattern Envelope",
                  "Type-normalized L(r) − r\n95% conditional label null\n(tissue-geometry conditioned)",
                  "#FFFFFF", "#DC2626", "#991B1B")
        _arrow(ax_top, 0.228, 0.25, 0.262, 0.25, "#DC2626")
        _arrow(ax_top, 0.478, 0.25, 0.512, 0.25, "#DC2626")
        _arrow(ax_top, 0.738, 0.25, 0.767, 0.25, "#DC2626")

        ax_top.text(
            0.5, 0.005,
            "Two independent descriptive arms (no mechanistic cross-cohort link claimed) · Every output set certified by SHA-256 completion manifests",
            transform=ax_top.transAxes, ha="center", va="bottom", fontsize=8.5, style="italic", color="#4B5563"
        )

        # Bottom Panel A: RNA-protein concordance hexbin
        ax_a = fig.add_subplot(gs[1, 0])
        hb = ax_a.hexbin(rp["rna"], rp["protein"], gridsize=38, bins="log", cmap="viridis", mincnt=1)
        for g, dx, dy in [("TMSB4X", -44, -14), ("PPBP", -36, 9), ("PF4", -28, -15)]:
            if g in rp.index:
                gx, gy = float(rp.loc[g, "rna"]), float(rp.loc[g, "protein"])
                ax_a.scatter([gx], [gy], s=22, color="#FF6B35", edgecolor="white", lw=0.6, zorder=5)
                ax_a.annotate(g, (gx, gy), xytext=(dx, dy), textcoords="offset points",
                              fontsize=7.5, fontweight="bold", color="#111111")
        ax_a.set_xlabel("Mean log1p RNA (purified platelets)", fontsize=9)
        ax_a.set_ylabel("ln(1 + protein ppm)", fontsize=9)
        ax_a.set_title(f"A  RNA–Protein Concordance\n{stats['n_genes']:,} genes · ρ={stats['spearman_r']:.3f}, r={stats['pearson_r']:.3f}",
                       fontsize=10, fontweight="bold", loc="left", pad=6)

        # Bottom Panel B: Patient-level Macrophage & VSMC shifts (or pooled fallback)
        ax_b = fig.add_subplot(gs[1, 1])
        if sec_file.exists():
            sec = pd.read_csv(sec_file)
            pat = sec.groupby(["patient", "group"], observed=True)[["Macrophage", "VSMC"]].mean().reset_index()
            rng = np.random.default_rng(42)
            pos = {("Macrophage", "Control"): 0.0, ("Macrophage", "Plaque"): 0.7,
                   ("VSMC", "Control"): 1.85, ("VSMC", "Plaque"): 2.55}
            for ct in ("Macrophage", "VSMC"):
                piv = pat.pivot(index="patient", columns="group", values=ct) * 100
                for _, row in piv.dropna(subset=["Control", "Plaque"]).iterrows():
                    ax_b.plot([pos[(ct, "Control")], pos[(ct, "Plaque")]],
                              [row["Control"], row["Plaque"]], color="#9CA3AF", lw=1.0, zorder=1)
                for grp, col in [("Control", "#4C72B0"), ("Plaque", "#C44E52")]:
                    vals = pat.loc[pat["group"] == grp, ct].to_numpy(float) * 100
                    px = pos[(ct, grp)]
                    ax_b.scatter(px + rng.uniform(-0.06, 0.06, len(vals)), vals, s=30,
                                 color=col, edgecolor="white", lw=0.5, zorder=3,
                                 label=grp if ct == "Macrophage" else None)
                    ax_b.plot([px - 0.14, px + 0.14], [np.median(vals)] * 2, color="#111111", lw=2.0, zorder=4)
            ax_b.set_xticks([0.35, 2.2])
            ax_b.set_xticklabels(["Macrophage\n(Ctrl → Plaque)", "VSMC\n(Ctrl → Plaque)"], fontsize=8.8)
            ax_b.set_ylim(-2, 100)
            ax_b.set_ylabel("% of cells per patient", fontsize=9)
            ax_b.yaxis.grid(True, linestyle="--", alpha=0.3)
            ax_b.set_axisbelow(True)
            ax_b.legend(frameon=False, fontsize=8, loc="upper left")
            ax_b.set_title("B  Patient Cellular Remodeling\n(4 paired + 8 plaque carotid pts)",
                           fontsize=10, fontweight="bold", loc="left", pad=6)
        else:
            (comp[["Macrophage", "VSMC"]].T * 100).plot.bar(ax=ax_b, color=["#4C72B0", "#C44E52"], rot=0)
            ax_b.set_ylabel("% of pooled cells", fontsize=9)
            ax_b.set_title("B  Descriptive Panel1 Composition", fontsize=10, fontweight="bold", loc="left", pad=6)

        # Bottom Panel C: Subregion cellular architecture
        ax_c = fig.add_subplot(gs[1, 2])
        cols_s = [c for c in CT_ORDER if c in subreg.columns]
        (subreg[cols_s] * 100).plot.bar(
            stacked=True, ax=ax_c, width=0.68, color=[CT_COLORS[c] for c in cols_s], legend=False
        )
        ax_c.set_xticklabels(subreg.index, rotation=22, ha="right", fontsize=8.5)
        ax_c.set_xlabel("")
        ax_c.set_ylabel("% of plaque cells", fontsize=9)
        ax_c.set_ylim(0, 100)
        ax_c.set_title("C  Plaque Anatomical Subregions\n(Macrophage-rich FC/NC vs VSMC Media)",
                       fontsize=10, fontweight="bold", loc="left", pad=6)
        handles = [plt.Rectangle((0, 0), 1, 1, fc=CT_COLORS[c]) for c in cols_s[:4]]
        ax_c.legend(handles, ["VSMC", "Macrophage", "Inflam.", "Endoth."],
                    frameon=True, facecolor="white", framealpha=0.88, fontsize=7.2,
                    ncol=2, loc="lower left")

        fig.savefig(staged[png], dpi=200)
        fig.savefig(staged[pdf])
        plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
