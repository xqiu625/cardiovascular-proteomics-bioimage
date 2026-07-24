#!/usr/bin/env python
"""Build case-study figures for A3 (RNA-protein concordance) and A5 (Xenium spatial).
Reads Stage 06 + Stage 08 result CSVs; writes PNGs into case_study/figures/.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[3]
S6 = REPO / "scripts/06_transcriptome_proteome/results"
S8 = REPO / "scripts/08_spatial_imaging/results"
OUT = REPO / "case_study/figures"
OUT.mkdir(parents=True, exist_ok=True)
CT_ORDER = ["VSMC", "Macrophage", "Inflammatory_mixed_cell", "Endothelial",
            "CD8_Teff-cell", "Neutrophil", "Mast-cell", "Plasma-cell"]
plt.rcParams.update({"font.size": 10, "figure.dpi": 130})


def order(df):
    idx = [c for c in CT_ORDER if c in df.index]
    col = [c for c in CT_ORDER if c in df.columns]
    return df.loc[idx, col]


def heat(ax, df, title, vmax=None, cmap="RdBu_r"):
    df = order(df)
    v = vmax if vmax else np.nanpercentile(np.abs(df.values), 98)
    im = ax.imshow(df.values, cmap=cmap, vmin=-v, vmax=v)
    ax.set_xticks(range(df.shape[1])); ax.set_xticklabels(df.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(df.shape[0])); ax.set_yticklabels(df.index, fontsize=7)
    ax.set_title(title, fontsize=10)
    return im


# ---- Fig 1: composition by condition (Panel1) ----
comp = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel1_condition_composition.csv", index_col=0)
comp = comp[[c for c in CT_ORDER if c in comp.columns]]
fig, ax = plt.subplots(figsize=(8, 4))
x = np.arange(comp.shape[1]); w = 0.38
ax.bar(x - w/2, comp.loc["Control"].values*100, w, label="Control", color="#4C72B0")
ax.bar(x + w/2, comp.loc["Plaque"].values*100, w, label="Plaque", color="#C44E52")
ax.set_xticks(x); ax.set_xticklabels(comp.columns, rotation=35, ha="right", fontsize=8)
ax.set_ylabel("% of cells"); ax.set_title("Cell-type composition: Control vs Plaque (Xenium Panel1, 120,164 cells)")
ax.legend(); fig.tight_layout(); fig.savefig(OUT / "fig1_composition_condition.png"); plt.close(fig)

# ---- Fig 2: neighborhood enrichment heatmaps (Control / Plaque / delta) ----
zc = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel1_condition_nhood_z_Control.csv", index_col=0)
zp = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel1_condition_nhood_z_Plaque.csv", index_col=0)
zd = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel1_condition_nhood_delta_Plaque_minus_Control.csv", index_col=0)
vmax = np.nanpercentile(np.abs(np.r_[zc.values.ravel(), zp.values.ravel()]), 98)
fig, axs = plt.subplots(1, 3, figsize=(15, 5))
heat(axs[0], zc, "Control: neighborhood z", vmax=vmax)
im1 = heat(axs[1], zp, "Plaque: neighborhood z", vmax=vmax)
fig.colorbar(im1, ax=axs[1], fraction=0.046)
imd = heat(axs[2], zd, "Delta z (Plaque - Control)")
fig.colorbar(imd, ax=axs[2], fraction=0.046)
fig.suptitle("Cell-type co-localization remodeling in atherosclerotic plaque (squidpy, per-section graphs)", y=1.02)
fig.tight_layout(); fig.savefig(OUT / "fig2_nhood_condition_panel1.png", bbox_inches="tight"); plt.close(fig)

# ---- Fig 3: RNA-protein concordance ----
rp = pd.read_csv(S6 / "SC-MI-GSE269269_rna_protein.csv", index_col=0)
st = pd.read_csv(S6 / "SC-MI-GSE269269_concordance_stats.csv").iloc[0]
fig, ax = plt.subplots(figsize=(5.6, 5.2))
hb = ax.hexbin(rp["rna"], rp["protein"], gridsize=45, bins="log", cmap="viridis", mincnt=1)
fig.colorbar(hb, ax=ax, label="log10(N genes)")
ax.set_xlabel("Platelet scRNA-seq pseudobulk (log mean expr)")
ax.set_ylabel("PaxDb platelet proteome (log ppm)")
ax.set_title(f"RNA-protein concordance\nSpearman rho={st['spearman_r']:.3f}  Pearson r={st['pearson_r']:.3f}  (n={int(st['n_genes'])} genes)")
fig.tight_layout(); fig.savefig(OUT / "fig3_rna_protein_concordance.png"); plt.close(fig)

# ---- Fig 4: symptomatic vs asymptomatic delta (Panel1, within plaque) ----
sd = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel1_in_Plaque_symptomatic_nhood_delta_sympt._minus_asympt..csv", index_col=0)
fig, ax = plt.subplots(figsize=(6.4, 5.6))
im = heat(ax, sd, "Delta z: symptomatic - asymptomatic plaque (Panel1)")
fig.colorbar(im, ax=ax, fraction=0.046)
fig.tight_layout(); fig.savefig(OUT / "fig4_symptomatic_delta_panel1.png", bbox_inches="tight"); plt.close(fig)

# ---- Fig 5: Ripley's L ----
rip = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel1_condition_ripleyL_Panel1_P9_Pl.csv")
fig, ax = plt.subplots(figsize=(6.4, 5))
for ct in [c for c in CT_ORDER if c in rip["cell_type"].unique()]:
    s = rip[rip["cell_type"] == ct]
    ax.plot(s["bins"], s["stats"], label=ct, lw=1.6)
ax.set_xlabel("radius (um)"); ax.set_ylabel("Ripley's L(r)")
ax.set_title("Ripley's L by cell type (plaque section Panel1_P9_Pl)")
ax.legend(fontsize=7, ncol=2); fig.tight_layout(); fig.savefig(OUT / "fig5_ripley_L.png"); plt.close(fig)

# ---- Fig 6: cross-panel replication of condition delta z ----
d1 = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel1_condition_nhood_delta_Plaque_minus_Control.csv", index_col=0)
d2 = pd.read_csv(S8 / "SP-XENIUM-CAROTID_Panel2_condition_nhood_delta_Plaque_minus_Control.csv", index_col=0)
sh = [c for c in d1.columns if c in d2.columns]
d1, d2 = order(d1.loc[sh, sh]), order(d2.loc[sh, sh])
iu = np.triu_indices(d1.shape[0])
x1, y2 = d1.values[iu], d2.values[iu]
r = np.corrcoef(x1, y2)[0, 1]
fig, ax = plt.subplots(figsize=(5.4, 5.2))
ax.axhline(0, c="grey", lw=.6); ax.axvline(0, c="grey", lw=.6)
ax.scatter(x1, y2, s=28, color="#55A868", edgecolor="k", linewidth=.4)
lim = np.nanmax(np.abs(np.r_[x1, y2])) * 1.05
ax.plot([-lim, lim], [-lim, lim], "--", c="grey", lw=.8)
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xlabel("Panel1 delta z (Plaque - Control)"); ax.set_ylabel("Panel2 delta z (Plaque - Control)")
ax.set_title(f"Cross-panel replication of plaque neighborhood remodeling\nPearson r={r:.3f} (independent gene panels)")
fig.tight_layout(); fig.savefig(OUT / "fig6_crosspanel_replication.png"); plt.close(fig)

print("wrote figures:")
for p in sorted(OUT.glob("*.png")):
    print("  ", p.name, f"{p.stat().st_size//1024}KB")
