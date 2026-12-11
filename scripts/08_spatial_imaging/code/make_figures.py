#!/usr/bin/env python
"""Render publication-grade figures from verified stage outputs."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))
from platelet_cv import load_config, rna_protein_concordance
from platelet_cv.outputs import publish_run, verify_manifest

PRETTY_CT = {
    "CD8_Teff-cell": "CD8+ Teff",
    "Endothelial": "Endothelial",
    "Inflammatory_mixed_cell": "Inflam. Mixed",
    "Macrophage": "Macrophage",
    "Mast-cell": "Mast Cell",
    "Neutrophil": "Neutrophil",
    "Plasma-cell": "Plasma Cell",
    "VSMC": "VSMC",
}

CT_ORDER = [
    "VSMC", "Macrophage", "Inflammatory_mixed_cell", "Endothelial",
    "CD8_Teff-cell", "Neutrophil", "Mast-cell", "Plasma-cell",
]

PALETTE_COND = {"Control": "#4C72B0", "Plaque": "#C44E52"}


def _clean_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _plot_fig1(comp_file: Path, sec_comp_file: Path | None, out_path: Path):
    comp = pd.read_csv(comp_file, index_col=0)
    cols = [c for c in CT_ORDER if c in comp.columns] + [c for c in comp.columns if c not in CT_ORDER]
    comp = comp[cols]
    pretty = [PRETTY_CT.get(c, c.replace("_", " ")) for c in cols]

    has_sec = sec_comp_file is not None and sec_comp_file.exists()
    if has_sec:
        sec = pd.read_csv(sec_comp_file)
        n_ctrl_cells = int(sec.loc[sec["group"] == "Control", "n_cells"].sum())
        n_plq_cells = int(sec.loc[sec["group"] == "Plaque", "n_cells"].sum())
        n_ctrl_pat = int(sec.loc[sec["group"] == "Control", "patient"].nunique())
        n_plq_pat = int(sec.loc[sec["group"] == "Plaque", "patient"].nunique())
        fig, (ax1, ax2) = plt.subplots(
            1, 2, figsize=(13.2, 5.2), gridspec_kw={"width_ratios": [1.55, 1.0]}
        )
    else:
        fig, ax1 = plt.subplots(figsize=(9.5, 5.0))
        ax2 = None

    x = np.arange(len(cols))
    w = 0.37
    ctrl_vals = comp.loc["Control"].to_numpy(float) * 100
    plq_vals = comp.loc["Plaque"].to_numpy(float) * 100

    lbl_ctrl = f"Control (n={n_ctrl_pat} pts, {n_ctrl_cells:,} cells)" if has_sec else "Control"
    lbl_plq = f"Plaque (n={n_plq_pat} pts, {n_plq_cells:,} cells)" if has_sec else "Plaque"

    b1 = ax1.bar(x - w / 2, ctrl_vals, width=w, color=PALETTE_COND["Control"], label=lbl_ctrl, edgecolor="white", lw=0.6)
    b2 = ax1.bar(x + w / 2, plq_vals, width=w, color=PALETTE_COND["Plaque"], label=lbl_plq, edgecolor="white", lw=0.6)
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            if h >= 1.5:
                ax1.text(bar.get_x() + bar.get_width() / 2, h + 1.0, f"{h:.1f}%",
                         ha="center", va="bottom", fontsize=7.5, color="#333333")
    ax1.set_xticks(x)
    ax1.set_xticklabels(pretty, rotation=28, ha="right", fontsize=9)
    ax1.set_ylabel("% of pooled cells", fontsize=10)
    ax1.set_ylim(0, max(ctrl_vals.max(), plq_vals.max()) * 1.15)
    ax1.yaxis.grid(True, linestyle="--", alpha=0.35, color="#999999")
    ax1.set_axisbelow(True)
    ax1.set_title("A  Pooled cell-type composition (Panel 1, descriptive)", fontsize=11, fontweight="bold", loc="left", pad=8)
    ax1.legend(frameon=False, fontsize=8.5, loc="upper right")
    _clean_ax(ax1)

    if has_sec and ax2 is not None:
        pat = sec.groupby(["patient", "group"], observed=True)[["Macrophage", "VSMC"]].mean().reset_index()
        rng = np.random.default_rng(42)
        positions = {("Macrophage", "Control"): 0.0, ("Macrophage", "Plaque"): 0.75,
                     ("VSMC", "Control"): 2.0, ("VSMC", "Plaque"): 2.75}
        for ct_name in ("Macrophage", "VSMC"):
            piv = pat.pivot(index="patient", columns="group", values=ct_name) * 100
            for _, row in piv.dropna(subset=["Control", "Plaque"]).iterrows():
                ax2.plot([positions[(ct_name, "Control")], positions[(ct_name, "Plaque")]],
                         [row["Control"], row["Plaque"]], color="#888888", lw=1.1, alpha=0.65, zorder=1)
            for grp in ("Control", "Plaque"):
                vals = pat.loc[pat["group"] == grp, ct_name].to_numpy(float) * 100
                px = positions[(ct_name, grp)]
                jitter = rng.uniform(-0.07, 0.07, size=len(vals))
                ax2.scatter(px + jitter, vals, s=42, color=PALETTE_COND[grp], edgecolor="white",
                            lw=0.7, zorder=3, label=grp if ct_name == "Macrophage" else None)
                med = float(np.median(vals))
                ax2.plot([px - 0.16, px + 0.16], [med, med], color="#111111", lw=2.2, zorder=4)
        ax2.set_xticks([0.0, 0.75, 2.0, 2.75])
        ax2.set_xticklabels(["Ctrl", "Plaque", "Ctrl", "Plaque"], fontsize=9)
        ax2.text(0.375, -13.5, "Macrophage", ha="center", va="top", fontsize=9.5, fontweight="bold")
        ax2.text(2.375, -13.5, "VSMC", ha="center", va="top", fontsize=9.5, fontweight="bold")
        ax2.set_ylim(-2, 100)
        ax2.set_ylabel("% of cells per patient", fontsize=10)
        ax2.yaxis.grid(True, linestyle="--", alpha=0.35, color="#999999")
        ax2.set_axisbelow(True)
        ax2.set_title("B  Per-patient shifts (lines = 4 paired pts)", fontsize=11, fontweight="bold", loc="left", pad=8)
        ax2.legend(frameon=False, fontsize=8.5, loc="upper left")
        _clean_ax(ax2)

    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_fig3(rp_file: Path, stats_file: Path, out_path: Path):
    rp = pd.read_csv(rp_file, index_col=0)
    _, stats = rna_protein_concordance(rp["rna"], rp["protein"])
    extra = pd.read_csv(stats_file).iloc[0].to_dict() if stats_file.exists() else {}

    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    hb = ax.hexbin(rp["rna"], rp["protein"], gridsize=45, bins="log", cmap="viridis", mincnt=1)
    cb = fig.colorbar(hb, ax=ax, pad=0.02)
    cb.set_label("Genes per hexagon (log10 count)", fontsize=9.5)

    # Binned median trend across deciles of expressed RNA
    pos_rna = rp[rp["rna"] > 0].copy()
    if len(pos_rna) >= 100:
        pos_rna["bin"] = pd.qcut(pos_rna["rna"], q=14, duplicates="drop")
        trend = pos_rna.groupby("bin", observed=True).agg(x=("rna", "median"), y=("protein", "median"))
        ax.plot(trend["x"], trend["y"], color="#FF6B35", lw=2.0, linestyle="-",
                label="Binned median trend", zorder=4)

    # Annotate canonical platelet markers
    highlight = {
        "TMSB4X": (-62, -4),
        "PPBP": (-24, 20),
        "PF4": (-34, -22),
        "ACTB": (-54, 14),
        "TUBB1": (10, -16),
        "MYH9": (-44, 12),
    }
    for gene, (dx, dy) in highlight.items():
        if gene in rp.index:
            gx, gy = float(rp.loc[gene, "rna"]), float(rp.loc[gene, "protein"])
            ax.scatter([gx], [gy], s=36, color="#FF6B35", edgecolor="white", lw=0.8, zorder=5)
            ax.annotate(
                gene, xy=(gx, gy), xytext=(dx, dy), textcoords="offset points",
                fontsize=8.5, fontweight="bold", color="#1A1A1A",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#CCCCCC", alpha=0.88),
                arrowprops=dict(arrowstyle="-", color="#555555", lw=0.8),
                zorder=6,
            )

    sub = f"n = {stats['n_genes']:,} shared genes · Spearman ρ = {stats['spearman_r']:.3f} · Pearson r = {stats['pearson_r']:.3f}"
    if "donor_balanced_spearman_r" in extra and pd.notna(extra["donor_balanced_spearman_r"]):
        sub += f"\n(Donor-balanced RNA mean: Spearman ρ = {float(extra['donor_balanced_spearman_r']):.3f})"
    ax.set_xlabel("Mean log1p-normalized RNA expression (GSE269269 purified platelets)", fontsize=9.8)
    ax.set_ylabel("ln(1 + protein ppm) (PaxDb integrated platelet reference)", fontsize=9.8)
    ax.set_title(f"Platelet RNA–Protein Reference Concordance\n{sub}", fontsize=10.5, pad=10)
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=8.5, loc="lower right")
    _clean_ax(ax)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_spatial_suite(delta_file: Path, pat_nhood_file: Path | None, rip_file: Path,
                        fig2_out: Path, fig5_out: Path):
    delta = pd.read_csv(delta_file, index_col=0)
    order = [c for c in CT_ORDER if c in delta.index] + [c for c in delta.index if c not in CT_ORDER]
    delta = delta.loc[order, order]
    pretty = [PRETTY_CT.get(c, c.replace("_", " ")) for c in order]

    has_oe = pat_nhood_file is not None and pat_nhood_file.exists()
    if has_oe:
        pat_df = pd.read_csv(pat_nhood_file)
        diff_col = next((c for c in pat_df.columns if c.startswith("median_diff_")), None)
        oe_mat = pat_df.pivot(index="type_a", columns="type_b", values=diff_col).reindex(index=order, columns=order)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.8))
        v_oe = max(1.0, float(np.nanmax(np.abs(oe_mat.to_numpy()))))
        im1 = ax1.imshow(oe_mat, cmap="RdBu_r", vmin=-v_oe, vmax=v_oe)
        for i in range(len(order)):
            for j in range(len(order)):
                val = oe_mat.iloc[i, j]
                if np.isfinite(val):
                    txt_c = "white" if abs(val) > 0.62 * v_oe else "#222222"
                    ax1.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=7.5, color=txt_c)
        ax1.set_xticks(range(len(order)), pretty, rotation=40, ha="right", fontsize=8.5)
        ax1.set_yticks(range(len(order)), pretty, fontsize=8.5)
        ax1.set_title("A  Size-invariant patient median Δ log₂(O/E)\nPlaque − Control (section-restricted Delaunay)", fontsize=10.5, fontweight="bold", pad=8)
        cb1 = fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04)
        cb1.set_label("Δ log₂(O/E)", fontsize=9)
    else:
        fig, ax2 = plt.subplots(figsize=(7.2, 6.0))

    v_z = float(np.nanmax(np.abs(delta.to_numpy())))
    im2 = ax2.imshow(delta, cmap="RdBu_r", vmin=-v_z, vmax=v_z)
    for i in range(len(order)):
        for j in range(len(order)):
            val = delta.iloc[i, j]
            if np.isfinite(val):
                txt_c = "white" if abs(val) > 0.62 * v_z else "#222222"
                ax2.text(j, i, f"{val:+.0f}", ha="center", va="center", fontsize=7.2, color=txt_c)
    ax2.set_xticks(range(len(order)), pretty, rotation=40, ha="right", fontsize=8.5)
    ax2.set_yticks(range(len(order)), pretty, fontsize=8.5)
    title_b = ("B  Descriptive pooled Δz (N-dependent, not effect size)\n"
               "Section-restricted permutations: Plaque − Control") if has_oe else (
               "Descriptive pooled Δz: Plaque − Control\nNot a patient-level effect estimate")
    ax2.set_title(title_b, fontsize=10.5, fontweight="bold", pad=8)
    cb2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.04)
    cb2.set_label("Pooled Δz", fontsize=9)
    fig.tight_layout()
    fig.savefig(fig2_out, dpi=180, bbox_inches="tight")
    plt.close(fig)

    # Ripley L(r) - r in clean 2x4 grid
    rip = pd.read_csv(rip_file)
    types = [c for c in CT_ORDER if c in set(rip["cell_type"])] + [
        c for c in sorted(rip["cell_type"].unique()) if c not in CT_ORDER
    ]
    ncols = 4
    nrows = int(np.ceil(len(types) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(13.5, 3.2 * nrows), sharex=True)
    axes_flat = axes.ravel()
    for ax, ct in zip(axes_flat, types):
        data = rip[rip["cell_type"] == ct]
        n_c = int(data["n_cells"].iloc[0])
        ax.fill_between(data["radius_um"], data["label_null_low"], data["label_null_high"],
                        color="#4C72B0", alpha=0.22, label="95% pointwise label null")
        ax.axhline(0, color="#999999", lw=0.8, linestyle=":")
        ax.plot(data["radius_um"], data["L_minus_r"], color="#C44E52", lw=2.0, label="Observed L(r) − r")
        ax.set_title(f"{PRETTY_CT.get(ct, ct)} (n={n_c:,})", fontsize=9.8, fontweight="bold")
        _clean_ax(ax)
    for ax in axes_flat[len(types):]:
        ax.axis("off")
    for ax in axes_flat[(nrows - 1) * ncols:]:
        if ax.axison:
            ax.set_xlabel("Radius r (µm)", fontsize=9)
    for r in range(nrows):
        axes[r, 0].set_ylabel("L(r) − r (µm)", fontsize=9)
    handles, labels = axes_flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.995),
               ncol=2, frameon=False, fontsize=9.5)
    fig.suptitle("Single-section Ripley L(r) − r vs. conditional random-label envelope (Panel1_P9_Pl)\n"
                 "Compare observed curve against tissue-conditioned null band, not zero",
                 fontsize=11.5, fontweight="bold", y=1.06)
    fig.tight_layout()
    fig.savefig(fig5_out, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_platelet_qc_and_subpops(gate_file: Path, umap_file: Path, purity_file: Path, out_path: Path):
    gate = pd.read_csv(gate_file)
    umap = pd.read_csv(umap_file)
    purity = pd.read_csv(purity_file)

    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(15.5, 4.8), gridspec_kw={"width_ratios": [1.05, 1.0, 1.35]}
    )

    # Panel A: Gating scatter
    bg = gate[~gate["passed_platelet_gate"]]
    fg = gate[gate["passed_platelet_gate"]]
    ax1.scatter(bg["platelet_score"], bg["non_platelet_max"], s=6, alpha=0.35, color="#9AA5B1",
                label=f"Excluded PBMC/RBC (bg sample, n={len(bg):,})", linewidths=0, rasterized=True)
    ax1.scatter(fg["platelet_score"], fg["non_platelet_max"], s=10, alpha=0.80, color="#C44E52",
                label=f"Purified platelets (n={len(fg):,})", linewidths=0, rasterized=True)
    ax1.axvline(2.0, color="#222222", lw=1.1, linestyle="--")
    ax1.axhline(3.5, color="#222222", lw=1.1, linestyle="--")
    xs = np.linspace(2.0, max(6.5, float(gate["platelet_score"].max())), 50)
    ax1.plot(xs, np.minimum(xs - 0.5, 3.5), color="#222222", lw=1.1, linestyle=":")
    ax1.set_xlabel("Platelet score: mean log1p(CP10K)", fontsize=9.5)
    ax1.set_ylabel("Contaminant score: max non-platelet log1p(CP10K)", fontsize=9.5)
    ax1.set_title("A  Per-cell platelet gate (GSE269269)", fontsize=10.5, fontweight="bold", loc="left", pad=8)
    ax1.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=8, loc="upper right")
    _clean_ax(ax1)

    # Panel B: Harmony UMAP
    clusters = sorted(umap["subpop"].astype(str).unique(), key=lambda s: int(s) if s.isdigit() else s)
    cmap = plt.get_cmap("tab10")
    for idx, cl in enumerate(clusters):
        sub = umap[umap["subpop"].astype(str) == cl]
        ax2.scatter(sub["umap_1"], sub["umap_2"], s=12, alpha=0.85, color=cmap(idx % 10),
                    label=f"C{cl} ({len(sub)})", linewidths=0)
    ax2.set_xlabel("UMAP 1 (Harmony)", fontsize=9.5)
    ax2.set_ylabel("UMAP 2 (Harmony)", fontsize=9.5)
    ax2.set_title(f"B  Purified platelet subpopulations (n={len(umap):,})", fontsize=10.5, fontweight="bold", loc="left", pad=8)
    ax2.legend(frameon=False, fontsize=7.8, ncol=2, loc="best", markerscale=1.4)
    _clean_ax(ax2)

    # Panel C: Purity DotPlot
    gene_order = ["PPBP", "PF4", "GP9", "ITGA2B", "TUBB1", "NRGN", "TMSB4X",
                  "PTPRC", "LYZ", "S100A9", "CD3E", "CD79A", "NKG7", "HBB"]
    genes = [g for g in gene_order if g in set(purity["gene"])]
    p_sub = purity[purity["gene"].isin(genes)].copy()
    p_sub["cluster"] = p_sub["cluster"].astype(str)
    cl_order = sorted(p_sub["cluster"].unique(), key=lambda s: int(s) if s.isdigit() else s)
    gx_map = {g: i for i, g in enumerate(genes)}
    cy_map = {c: i for i, c in enumerate(cl_order)}
    xs_dot = [gx_map[g] for g in p_sub["gene"]]
    ys_dot = [cy_map[c] for c in p_sub["cluster"]]
    sizes = np.clip(p_sub["frac_expr"].to_numpy(float) * 160.0, 4.0, 170.0)
    sc = ax3.scatter(xs_dot, ys_dot, s=sizes, c=p_sub["mean_expr"].to_numpy(float),
                     cmap="YlOrRd", vmin=0, vmax=max(5.0, float(p_sub["mean_expr"].max())),
                     edgecolor="#444444", lw=0.4)
    if "TMSB4X" in gx_map:
        ax3.axvline(gx_map["TMSB4X"] + 0.5, color="#555555", lw=1.0, linestyle="--")
        ax3.text(gx_map["TMSB4X"] / 2, len(cl_order) - 0.35, "Platelet markers", ha="center", va="bottom",
                 fontsize=8.2, fontweight="bold", color="#991B1B")
        ax3.text(gx_map["TMSB4X"] + 0.5 + (len(genes) - gx_map["TMSB4X"] - 1) / 2, len(cl_order) - 0.35,
                 "Lineage contaminants", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#4B5563")
    ax3.set_xticks(range(len(genes)), genes, rotation=45, ha="right", fontsize=8.5)
    ax3.set_yticks(range(len(cl_order)), [f"C{c}" for c in cl_order], fontsize=8.8)
    ax3.set_ylim(-0.6, len(cl_order) + 0.15)
    ax3.set_title("C  Cluster purity (size = % expr, color = mean log1p)", fontsize=10.5, fontweight="bold", loc="left", pad=8)
    cb3 = fig.colorbar(sc, ax=ax3, fraction=0.04, pad=0.03)
    cb3.set_label("Mean log1p expr", fontsize=8.5)
    _clean_ax(ax3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_ml_donor_cv(oof_file: Path, summary_file: Path, out_path: Path):
    oof = pd.read_csv(oof_file)
    summ = pd.read_csv(summary_file).set_index("model")
    models = list(summ.index)
    pretty_m = {"xgboost": "XGBoost (cell-level)", "dnn": "Binary DNN (cell-level)",
                "pseudobulk_logreg": "Pseudobulk L2 LogReg (donor-level)"}

    fig, axes = plt.subplots(1, len(models), figsize=(5.2 * len(models), 4.6), sharey=True, squeeze=False)
    rng = np.random.default_rng(7)
    for ax, m in zip(axes.ravel(), models):
        sub = oof[oof["model"] == m]
        for x_pos, (lbl, name, col) in enumerate([("non_plaque_rupture", "NPR (n=5)", "#4C72B0"),
                                                  ("plaque_rupture", "PR (n=5)", "#C44E52")]):
            g = sub[sub["true_label"] == lbl].sort_values("mean_prob").reset_index(drop=True)
            vals = g["mean_prob"].to_numpy(float)
            sizes = np.clip(np.sqrt(g["n_cells"].to_numpy(float)) * 8.0, 35.0, 240.0)
            offsets = np.linspace(-0.11, 0.11, len(vals)) if len(vals) > 1 else np.array([0.0])
            xs_pts = x_pos + offsets
            ax.scatter(xs_pts, vals, s=sizes, color=col, alpha=0.85, edgecolor="white", lw=0.8, zorder=3)
            last_y_label = -1.0
            for idx_p, (jx, vy, dn) in enumerate(zip(xs_pts, vals, g["donor"])):
                ly = vy if vy - last_y_label >= 0.055 else last_y_label + 0.055
                last_y_label = ly
                side_right = (idx_p % 2 == 0)
                tx = x_pos + (0.21 if side_right else -0.21)
                ax.annotate(
                    str(dn), xy=(jx, vy), xytext=(tx, ly),
                    ha="left" if side_right else "right", va="center",
                    fontsize=7.8, color="#222222",
                    arrowprops=dict(arrowstyle="-", color="#999999", lw=0.6),
                )
            if len(vals):
                ax.plot([x_pos - 0.18, x_pos + 0.18], [np.median(vals), np.median(vals)], color="#111111", lw=2.2, zorder=4)
        ax.axhline(0.5, color="#888888", lw=0.9, linestyle="--")
        ax.set_xticks([0, 1], ["NPR (n=5)", "PR (n=5)"], fontsize=9.5)
        ax.set_xlim(-0.55, 1.55)
        ax.set_ylim(-0.05, 1.05)
        row = summ.loc[m]
        ax.set_title(
            f"{pretty_m.get(m, m)}\nDonor OOF AUC = {row['donor_oof_auc']:.2f} · Cell fold AUC = {row['mean']:.2f} ± {row['sd']:.2f}",
            fontsize=9.8, fontweight="bold", pad=8
        )
        _clean_ax(ax)
    axes[0, 0].set_ylabel("Out-of-fold predicted P(plaque rupture)", fontsize=9.8)
    fig.suptitle("Leakage-free donor-disjoint 5-fold CV (GSE269269 purified platelets, n=10 donors)\n"
                 "Point size ∝ √(gated cells per donor); null separation highlights small-n donor limits",
                 fontsize=10.8, fontweight="bold", y=1.05)
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()
    cfg = load_config(REPO / args.config)
    if args.overwrite:
        cfg.setdefault("outputs", {})["overwrite"] = True
    s1 = REPO / "scripts/01_ingest_qc/results"
    s3 = REPO / "scripts/03_subpopulations/results"
    s4 = REPO / "scripts/04_ml_severity_outcome/results"
    s6 = REPO / "scripts/06_transcriptome_proteome/results"
    s8 = REPO / "scripts/08_spatial_imaging/results"
    out = REPO / "case_study/figures"

    comp_file = s8 / "SP-XENIUM-CAROTID_Panel1_condition_composition.csv"
    sec_comp_file = s8 / "SP-XENIUM-CAROTID_Panel1_condition_composition_by_section.csv"
    rp_file = s6 / "SC-MI-GSE269269_rna_protein.csv"
    stats_file = s6 / "SC-MI-GSE269269_concordance_stats.csv"
    fig1, fig3 = out / "fig1_composition_condition.png", out / "fig3_rna_protein_concordance.png"
    desc_inputs = [comp_file, rp_file, stats_file]
    if sec_comp_file.exists():
        desc_inputs.append(sec_comp_file)
    with publish_run([fig1, fig3], cfg, desc_inputs, out / "descriptive.manifest.json") as staged:
        _plot_fig1(comp_file, sec_comp_file if sec_comp_file.exists() else None, staged[fig1])
        _plot_fig3(rp_file, stats_file, staged[fig3])

    tag = "SP-XENIUM-CAROTID_Panel1_condition"
    spatial_manifest = s8 / f"{tag}.manifest.json"
    if spatial_manifest.exists():
        record = verify_manifest(spatial_manifest)
        rip_files = list(s8.glob(f"{tag}_ripley_label_envelope_*.csv"))
        delta_file = s8 / f"{tag}_descriptive_delta_Plaque_minus_Control.csv"
        pat_nhood_file = s8 / f"{tag}_patient_nhood_log2oe_summary.csv"
        if len(rip_files) != 1 or any(str(p.relative_to(REPO)) not in record["outputs_sha256"] for p in [delta_file, *rip_files]):
            raise ValueError("Spatial plot inputs must belong to the verified run")
        sp_inputs = [spatial_manifest, delta_file, rip_files[0]]
        if pat_nhood_file.exists():
            sp_inputs.append(pat_nhood_file)
        fig2, fig5 = out / "fig2_descriptive_delta.png", out / "fig5_ripley_label_envelope.png"
        with publish_run([fig2, fig5], cfg, sp_inputs, out / "spatial_plots.manifest.json") as staged:
            _plot_spatial_suite(delta_file, pat_nhood_file if pat_nhood_file.exists() else None,
                                rip_files[0], staged[fig2], staged[fig5])
    else:
        print("No corrected spatial manifest: only retained descriptive figures were rebuilt.")

    gate_file = s1 / "SC-MI-GSE269269_gating_sample.csv"
    s3_manifest = s3 / "SC-MI-GSE269269.manifest.json"
    umap_file = s3 / "SC-MI-GSE269269_umap.csv"
    purity_file = s3 / "SC-MI-GSE269269_purity_markers.csv"
    if s3_manifest.exists() and gate_file.exists() and umap_file.exists() and purity_file.exists():
        verify_manifest(s3_manifest)
        fig10 = out / "fig10_platelet_qc_and_subpops.png"
        with publish_run([fig10], cfg, [s3_manifest, gate_file, umap_file, purity_file],
                         out / "platelet_qc_subpops.manifest.json") as staged:
            _plot_platelet_qc_and_subpops(gate_file, umap_file, purity_file, staged[fig10])

    s4_manifest = s4 / "SC-MI-GSE269269.manifest.json"
    oof_file = s4 / "SC-MI-GSE269269_donor_oof.csv"
    ml_summ = s4 / "SC-MI-GSE269269_auc_summary.csv"
    if s4_manifest.exists() and oof_file.exists() and ml_summ.exists():
        verify_manifest(s4_manifest)
        fig11 = out / "fig11_ml_donor_cv.png"
        with publish_run([fig11], cfg, [s4_manifest, oof_file, ml_summ],
                         out / "ml_donor_cv.manifest.json") as staged:
            _plot_ml_donor_cv(oof_file, ml_summ, staged[fig11])

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
