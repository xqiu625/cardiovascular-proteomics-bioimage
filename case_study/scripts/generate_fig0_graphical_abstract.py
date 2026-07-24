#!/usr/bin/env python3
"""Generate Fig. 0 graphical abstract for the case study README."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import patches
from matplotlib.gridspec import GridSpec
from PIL import Image


ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "case_study" / "figures"
OUT_PNG = FIG_DIR / "fig0_graphical_abstract.png"
OUT_PDF = FIG_DIR / "fig0_graphical_abstract.pdf"

COLORS = {
    "deep": "#005A9C",
    "dark": "#003B68",
    "pale": "#E8F3FA",
    "line": "#D7E3EC",
    "text": "#17313D",
    "muted": "#6B7C86",
    "vsmc": "#5B7C99",
    "mac": "#C44E52",
    "neut": "#F28E2B",
    "endo": "#59A14F",
}


def setup_ax(ax, letter: str, title: str, inside: bool = True) -> None:
    ax.set_facecolor("white")
    for spine in ax.spines.values():
        spine.set_color("#D7E3EC")
        spine.set_linewidth(1.2)
    ax.tick_params(labelsize=11, colors=COLORS["muted"])
    if inside:
        lx, tx, y, va = 0.02, 0.11, 0.98, "top"
    else:
        lx, tx, y, va = 0.0, 0.09, 1.07, "bottom"
    ax.text(
        lx,
        y,
        letter,
        transform=ax.transAxes,
        va=va,
        ha="left",
        fontsize=28,
        fontweight="bold",
        color=COLORS["dark"],
    )
    ax.text(
        tx,
        y,
        title,
        transform=ax.transAxes,
        va=va,
        ha="left",
        fontsize=18,
        fontweight="bold",
        color=COLORS["text"],
    )


def draw_workflow(ax) -> None:
    setup_ax(ax, "A", "Workflow")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    arms = [
        ("Platelet\nscRNA-seq", "pseudobulk", (0.12, 0.62), COLORS["deep"]),
        ("PaxDb\nproteome", "ppm", (0.12, 0.38), "#8FA7B8"),
        ("Xenium\ncarotid", "Delaunay graph", (0.12, 0.14), COLORS["mac"]),
    ]
    for label, sub, (x, y), color in arms:
        ax.add_patch(
            patches.FancyBboxPatch(
                (x - 0.08, y - 0.07),
                0.25,
                0.13,
                boxstyle="round,pad=0.012,rounding_size=0.025",
                facecolor="#F8FBFD",
                edgecolor=color,
                linewidth=2,
            )
        )
        ax.text(x + 0.045, y + 0.015, label, ha="center", va="center", fontsize=15, fontweight="bold", color=COLORS["text"])
        ax.text(x + 0.045, y - 0.04, sub, ha="center", va="center", fontsize=12, color=COLORS["muted"])
        ax.annotate("", xy=(0.46, 0.38), xytext=(x + 0.18, y), arrowprops=dict(arrowstyle="->", lw=2.5, color=color))

    ax.add_patch(
        patches.Circle((0.49, 0.38), 0.11, facecolor=COLORS["pale"], edgecolor=COLORS["deep"], linewidth=2.5)
    )
    ax.text(0.49, 0.405, "statistics\n& ML", ha="center", va="center", fontsize=17, fontweight="bold", color=COLORS["dark"])
    ax.annotate("", xy=(0.73, 0.38), xytext=(0.61, 0.38), arrowprops=dict(arrowstyle="->", lw=3, color=COLORS["deep"]))

    for i, (txt, color) in enumerate([("RNA-protein\nconcordance", COLORS["deep"]), ("Plaque\nremodeling", COLORS["mac"]), ("Spatial\nclustering", COLORS["endo"])]):
        y = 0.62 - i * 0.24
        ax.add_patch(
            patches.FancyBboxPatch(
                (0.73, y - 0.07),
                0.22,
                0.13,
                boxstyle="round,pad=0.012,rounding_size=0.025",
                facecolor="white",
                edgecolor=color,
                linewidth=2,
            )
        )
        ax.text(0.84, y, txt, ha="center", va="center", fontsize=14, fontweight="bold", color=COLORS["text"])

    ax.text(0.06, 0.86, "120,164 cells · 16 sections · 2 panels", fontsize=16, fontweight="bold", color=COLORS["deep"])


def draw_rna_protein(ax) -> None:
    setup_ax(ax, "B", "RNA-protein concordance")
    df = pd.read_csv(ROOT / "scripts/06_transcriptome_proteome/results/SC-MI-GSE269269_rna_protein.csv")
    stats = pd.read_csv(ROOT / "scripts/06_transcriptome_proteome/results/SC-MI-GSE269269_concordance_stats.csv").iloc[0]
    x = np.log10(df["rna"].to_numpy() + 1e-4)
    y = np.log10(df["protein"].to_numpy() + 1e-4)
    ax.scatter(x, y, s=8, c="#9AA8B2", alpha=0.28, edgecolors="none")
    lo = min(x.min(), y.min())
    hi = max(x.max(), y.max())
    ax.plot([lo, hi], [lo, hi], color=COLORS["deep"], lw=2, alpha=0.8)
    ax.set_xlabel("log10 platelet RNA pseudobulk", fontsize=12)
    ax.set_ylabel("log10 PaxDb protein ppm", fontsize=12)
    ax.text(
        0.56,
        0.16,
        f"Spearman ρ = {stats['spearman_r']:.2f}\n{int(stats['n_genes']):,} shared genes",
        transform=ax.transAxes,
        fontsize=18,
        fontweight="bold",
        color=COLORS["dark"],
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=COLORS["line"], alpha=0.92),
    )


def draw_composition(ax) -> None:
    setup_ax(ax, "C", "Composition remodeling")
    df = pd.read_csv(ROOT / "scripts/08_spatial_imaging/results/SP-XENIUM-CAROTID_Panel1_composition_by_condition.csv").set_index("condition")
    cell_types = ["Macrophage", "VSMC"]
    vals = df.loc[["Control", "Plaque"], cell_types] * 100
    x = np.arange(len(cell_types))
    width = 0.34
    ax.bar(x - width / 2, vals.loc["Control"], width, label="Control", color="#C6D4DE")
    ax.bar(x + width / 2, vals.loc["Plaque"], width, label="Plaque", color=[COLORS["mac"], COLORS["vsmc"]])
    for i, ct in enumerate(cell_types):
        ax.plot([i - width / 2, i + width / 2], [vals.loc["Control", ct], vals.loc["Plaque", ct]], color=COLORS["dark"], lw=2)
        ypos = max(vals.loc[:, ct]) - 12 if ct == "VSMC" else max(vals.loc[:, ct]) + 5
        ax.text(i, ypos, f"{vals.loc['Control', ct]:.0f}%→{vals.loc['Plaque', ct]:.0f}%", ha="center", fontsize=17, fontweight="bold", color=COLORS["dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(["Macrophage", "VSMC"], fontsize=13)
    ax.set_ylabel("Cell fraction (%)", fontsize=12)
    ax.set_ylim(0, 95)
    ax.legend(frameon=False, loc="upper right", fontsize=11)


def draw_nhood(ax) -> None:
    setup_ax(ax, "D", "Neighborhood Δz", inside=False)
    df = pd.read_csv(ROOT / "scripts/08_spatial_imaging/results/SP-XENIUM-CAROTID_Panel1_condition_nhood_delta_Plaque_minus_Control.csv", index_col=0)
    keep = ["Macrophage", "VSMC", "Neutrophil", "Endothelial", "Inflammatory_mixed_cell"]
    mat = df.loc[keep, keep]
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-220, vmax=220)
    ax.set_xticks(np.arange(len(keep)))
    ax.set_yticks(np.arange(len(keep)))
    labels = ["Mac", "VSMC", "Neut", "Endo", "Inflam"]
    ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=11)
    ax.set_yticklabels(labels, fontsize=11)
    for (i, j), val in np.ndenumerate(mat.to_numpy()):
        if abs(val) > 150:
            ax.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=12, fontweight="bold", color="white")
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.ax.tick_params(labelsize=10)
    ax.text(
        0.03,
        0.08,
        "VSMC–VSMC +189\nMac–VSMC −216",
        transform=ax.transAxes,
        fontsize=17,
        fontweight="bold",
        color=COLORS["dark"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=COLORS["line"], alpha=0.9),
    )


def draw_spatial_map(ax) -> None:
    setup_ax(ax, "E", "Spatial map")
    img = Image.open(FIG_DIR / "fig9_spatial_map_P9.png")
    w, h = img.size
    crop = img.crop((int(w * 0.06), int(h * 0.04), int(w * 0.94), int(h * 0.94)))
    ax.imshow(crop)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.text(
        0.04,
        0.09,
        "Macrophage-rich necrotic core",
        transform=ax.transAxes,
        fontsize=18,
        fontweight="bold",
        color=COLORS["dark"],
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=COLORS["line"], alpha=0.92),
    )


def draw_ripley(ax) -> None:
    setup_ax(ax, "F", "Ripley's L")
    df = pd.read_csv(ROOT / "scripts/08_spatial_imaging/results/SP-XENIUM-CAROTID_Panel1_ripleyL_Panel1_P9_Pl.csv")
    selected = ["Macrophage", "VSMC", "Neutrophil", "Endothelial"]
    palette = {"Macrophage": COLORS["mac"], "VSMC": COLORS["vsmc"], "Neutrophil": COLORS["neut"], "Endothelial": COLORS["endo"]}
    for ct in selected:
        sub = df[df["cell_type"] == ct]
        ax.plot(sub["bins"], sub["stats"], lw=2.8, label=ct.replace("Endothelial", "Endo"), color=palette[ct])
    ax.axhline(0, color=COLORS["dark"], lw=1.7, ls="--", alpha=0.7)
    ax.set_xlabel("Radius r (µm)", fontsize=12)
    ax.set_ylabel("L(r)", fontsize=12)
    ax.legend(frameon=False, fontsize=11, loc="upper left", bbox_to_anchor=(0.02, 0.82))
    ax.text(0.57, 0.12, "L(r) > 0 = clustering", transform=ax.transAxes, fontsize=17, fontweight="bold", color=COLORS["dark"])


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
            "axes.titleweight": "bold",
        }
    )
    fig = plt.figure(figsize=(24, 2000 / 150), dpi=150)
    gs = GridSpec(
        4,
        3,
        figure=fig,
        height_ratios=[0.42, 1.0, 1.0, 0.26],
        hspace=0.34,
        wspace=0.20,
        left=0.035,
        right=0.985,
        top=0.97,
        bottom=0.055,
    )

    ax_title = fig.add_subplot(gs[0, :])
    ax_title.axis("off")
    ax_title.add_patch(
        patches.FancyBboxPatch(
            (0.0, 0.12),
            1.0,
            0.78,
            transform=ax_title.transAxes,
            boxstyle="round,pad=0.012,rounding_size=0.028",
            facecolor=COLORS["pale"],
            edgecolor=COLORS["line"],
            linewidth=1.5,
        )
    )
    ax_title.text(
        0.025,
        0.62,
        "From platelet transcriptomics to plaque spatial architecture",
        transform=ax_title.transAxes,
        fontsize=40,
        fontweight="bold",
        color=COLORS["text"],
        va="center",
    )
    ax_title.text(
        0.027,
        0.27,
        "scRNA-seq (GSE269269) + PaxDb proteome + Xenium carotid (Zenodo 17526248) → statistics & ML → findings",
        transform=ax_title.transAxes,
        fontsize=19,
        color=COLORS["dark"],
        va="center",
    )

    draw_workflow(fig.add_subplot(gs[1, 0]))
    draw_rna_protein(fig.add_subplot(gs[1, 1]))
    draw_composition(fig.add_subplot(gs[1, 2]))
    draw_nhood(fig.add_subplot(gs[2, 0]))
    draw_spatial_map(fig.add_subplot(gs[2, 1]))
    draw_ripley(fig.add_subplot(gs[2, 2]))

    ax_bottom = fig.add_subplot(gs[3, :])
    ax_bottom.axis("off")
    ax_bottom.add_patch(
        patches.FancyBboxPatch(
            (0, 0.10),
            1,
            0.78,
            transform=ax_bottom.transAxes,
            boxstyle="round,pad=0.008,rounding_size=0.03",
            facecolor=COLORS["dark"],
            edgecolor=COLORS["dark"],
        )
    )
    metrics = [
        "120,164 cells",
        "6,902 shared genes, ρ=0.49",
        "Δz +189 / −216",
        "2 panels replicated",
        "leakage-free ML (honest AUC)",
    ]
    xs = np.linspace(0.10, 0.90, len(metrics))
    for x, metric in zip(xs, metrics):
        ax_bottom.text(x, 0.51, metric, transform=ax_bottom.transAxes, ha="center", va="center", fontsize=18, fontweight="bold", color="white")
    for x in np.linspace(0.2, 0.8, 4):
        ax_bottom.text(x, 0.51, "·", transform=ax_bottom.transAxes, ha="center", va="center", fontsize=24, color="#BFD7E8")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=150)
    fig.savefig(OUT_PDF)
    plt.close(fig)
    print(OUT_PNG)
    print(OUT_PDF)


if __name__ == "__main__":
    main()
