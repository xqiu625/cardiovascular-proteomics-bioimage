#!/usr/bin/env python
"""Stage 08d (A5) - anatomical-compartment analysis of carotid plaque (Xenium Panel1).
Uses the deposit's histological subregion labels (sample_subregion: FC/NC/Intima/Media/...)
and signed distance-to-necrotic-core to quantify cell-type organization across plaque anatomy,
plus a spatial map of one section with region polygons overlaid (region_coordinates/).
"""
from __future__ import annotations
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))
from spatial_imaging import load_spatial  # noqa
from platelet_cv import load_config

PIXEL_UM = 0.2125
OUT = REPO / "case_study/figures"; OUT.mkdir(parents=True, exist_ok=True)
RES = REPO / "scripts/08_spatial_imaging/results"
CT = ["VSMC", "Macrophage", "Inflammatory_mixed_cell", "Endothelial",
      "CD8_Teff-cell", "Neutrophil", "Mast-cell", "Plasma-cell"]
CTCOL = dict(zip(CT, ["#4C72B0","#C44E52","#DD8452","#55A868","#8172B3","#937860","#DA8BC3","#8C8C8C"]))
ZONES = ["Lumen", "FC", "NC", "Intima", "Media", "Thrombus"]
plt.rcParams.update({"font.size": 10, "figure.dpi": 130})

cfg = load_config(REPO / "configs/hpcc.yaml")
a = load_spatial("SP-XENIUM-CAROTID", cfg, "Panel1")
plq = a[a.obs["condition"] == "Plaque"].copy()

# ---- 1) composition by anatomical subregion ----
comp = pd.crosstab(plq.obs["sample_subregion"], plq.obs["cell_type"], normalize="index")
comp = comp.reindex([z for z in ZONES if z in comp.index])[[c for c in CT if c in comp.columns]]
comp.to_csv(RES / "SP-XENIUM-CAROTID_Panel1_composition_by_subregion.csv")
fig, ax = plt.subplots(figsize=(8.5, 4.6))
bottom = np.zeros(comp.shape[0])
for c in comp.columns:
    ax.bar(comp.index, comp[c].values*100, bottom=bottom, label=c, color=CTCOL[c])
    bottom += comp[c].values*100
ax.set_ylabel("% of cells"); ax.set_ylim(0, 100)
ax.set_title("Cell-type composition across plaque anatomy (Xenium Panel1, histological subregions)")
ax.legend(fontsize=7, ncol=2, loc="upper right"); fig.tight_layout()
fig.savefig(OUT / "fig7_composition_by_subregion.png"); plt.close(fig)
print("subregion composition:\n" + comp.round(3).to_string())

# ---- 2) signed distance-to-necrotic-core gradient ----
d = plq.obs[["dist_to_NC", "cell_type"]].dropna(subset=["dist_to_NC"]).copy()
d["um"] = d["dist_to_NC"] * PIXEL_UM
edges = np.array([-150, -50, 0, 50, 100, 200, 350, 600, 1000])
d["bin"] = pd.cut(d["um"], edges)
frac = d.groupby("bin", observed=True)["cell_type"].value_counts(normalize=True).unstack().fillna(0)
centers = [iv.mid for iv in frac.index]
fig, ax = plt.subplots(figsize=(7.2, 4.8))
for c in ["Macrophage", "VSMC", "Inflammatory_mixed_cell", "Endothelial"]:
    if c in frac.columns:
        ax.plot(centers, frac[c].values*100, "-o", ms=4, label=c, color=CTCOL[c])
ax.axvline(0, c="grey", ls="--", lw=.8); ax.set_xlabel("signed distance to necrotic core (um; <0 = inside NC)")
ax.set_ylabel("% of cells in distance bin")
ax.set_title("Cell-type gradient around the necrotic core (plaque, Panel1)")
ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT / "fig8_NC_gradient.png"); plt.close(fig)
frac.to_csv(RES / "SP-XENIUM-CAROTID_Panel1_NC_distance_gradient.csv")
print("NC gradient (frac by bin):\n" + frac.round(3).to_string())

# ---- 3) spatial map of one section with region polygons ----
sec_id = "Panel1_P9_Pl"
sec = a[a.obs["original_sample"] == sec_id]
xp, yp = sec.obsm["spatial"][:, 0], sec.obsm["spatial"][:, 1]
rf = REPO.parent  # placeholder
region_csv = Path("/bigdata/godziklab/shared/Xinru/302038/data/raw/xenium_carotid/"
                  "region_coordinates/region_coordinates/Panel1_P9_D.csv")
reg = pd.read_csv(region_csv, skiprows=2)
print(f"section {sec_id}: cells x[{xp.min():.0f},{xp.max():.0f}] y[{yp.min():.0f},{yp.max():.0f}]")
print(f"region csv X[{reg.X.min():.0f},{reg.X.max():.0f}] Y[{reg.Y.min():.0f},{reg.Y.max():.0f}] labels={reg.Selection.unique().tolist()}")
fig, ax = plt.subplots(figsize=(8, 8))
for c in CT:
    m = sec.obs["cell_type"].to_numpy() == c
    if m.sum():
        ax.scatter(xp[m], yp[m], s=2, color=CTCOL[c], label=c, linewidths=0)
regcol = {"Lumen":"k","FC":"blue","NC":"red","Intima":"green","Media":"orange","Thrombus":"purple"}
for lab, g in reg.groupby("Selection"):
    ax.plot(g.X.values, g.Y.values, "-", lw=1.8, color=regcol.get(lab, "k"), label=f"region:{lab}")
ax.set_aspect("equal"); ax.invert_yaxis(); ax.set_title(f"Xenium section {sec_id}: cell types + histological regions")
ax.legend(fontsize=6, markerscale=3, ncol=2, loc="upper right"); ax.set_xlabel("x (um)"); ax.set_ylabel("y (um)")
fig.tight_layout(); fig.savefig(OUT / "fig9_spatial_map_P9.png"); plt.close(fig)
print("wrote fig7/8/9 + 2 CSVs")
