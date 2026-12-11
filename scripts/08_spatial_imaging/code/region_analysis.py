#!/usr/bin/env python
"""Composition in author-annotated regions and a centroid/polygon overlay."""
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
from spatial_imaging import load_spatial, spatial_source
from platelet_cv import load_config
from platelet_cv.outputs import publish_run

CT = ["VSMC", "Macrophage", "Inflammatory_mixed_cell", "Endothelial",
      "CD8_Teff-cell", "Neutrophil", "Mast-cell", "Plasma-cell"]
COLORS = dict(zip(CT, ["#4C72B0", "#C44E52", "#DD8452", "#55A868", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--region-csv", required=True, help="Xenium Explorer polygon CSV for Panel1_P9_Pl; X/Y in µm")
    args = ap.parse_args()
    cfg = load_config(REPO / args.config)
    source = spatial_source("SP-XENIUM-CAROTID", cfg, "Panel1")
    region_csv = Path(args.region_csv).resolve()
    out = REPO / "case_study/figures"
    comp_csv = REPO / "scripts/08_spatial_imaging/results/SP-XENIUM-CAROTID_Panel1_composition_by_subregion.csv"
    fig7, fig9 = out / "fig7_composition_by_subregion.png", out / "fig9_spatial_map_P9.png"
    with publish_run([comp_csv, fig7, fig9], cfg, [source, region_csv], out / "regions.manifest.json") as staged:
        a = load_spatial("SP-XENIUM-CAROTID", cfg, "Panel1")
        plq = a[a.obs.condition == "Plaque"]
        comp = pd.crosstab(plq.obs.sample_subregion, plq.obs.cell_type, normalize="index")
        zones = [z for z in ["Lumen", "FC", "NC", "Intima", "Media", "Thrombus"] if z in comp.index]
        comp = comp.loc[zones, [c for c in CT if c in comp.columns]]
        comp.to_csv(staged[comp_csv])
        ax = comp.plot.bar(stacked=True, figsize=(9, 5), color=[COLORS[c] for c in comp.columns])
        ax.set_ylabel("Fraction of pooled cells")
        ax.set_title("Composition within author-annotated plaque regions (descriptive)")
        ax.legend(fontsize=7, bbox_to_anchor=(1, 1)); ax.figure.tight_layout()
        ax.figure.savefig(staged[fig7], dpi=150); plt.close(ax.figure)
        sec = a[a.obs.original_sample == "Panel1_P9_Pl"]
        if sec.n_obs == 0:
            raise ValueError("Panel1_P9_Pl is absent")
        reg = pd.read_csv(region_csv, skiprows=2)
        if not np.isfinite(reg[["X", "Y"]].to_numpy(float)).all():
            raise ValueError("Invalid polygon coordinates")
        fig, ax = plt.subplots(figsize=(8, 8))
        for ct in CT:
            xy = sec.obsm["spatial"][sec.obs.cell_type.to_numpy() == ct]
            ax.scatter(xy[:, 0], xy[:, 1], s=2, color=COLORS[ct], label=ct, linewidths=0)
        for label, group in reg.groupby("Selection"):
            ax.plot(group.X, group.Y, lw=1, label=f"author region: {label}")
        ax.set_aspect("equal"); ax.invert_yaxis()
        ax.set(xlabel="x (µm)", ylabel="y (µm)", title="Panel1_P9_Pl: supplied cell types and histology polygons")
        ax.legend(fontsize=6, ncol=2); fig.tight_layout()
        fig.savefig(staged[fig9], dpi=150); plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
