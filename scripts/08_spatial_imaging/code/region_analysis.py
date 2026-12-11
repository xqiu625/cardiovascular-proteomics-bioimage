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


REGION_COLORS = {
    "Lumen": "#111111",
    "FC": "#0057B7",
    "Intima": "#009E73",
    "NC": "#D55E00",
    "Media": "#7A5195",
    "Thrombus": "#CC79A7",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--region-csv", required=True, help="Xenium Explorer polygon CSV for Panel1_P9_Pl; X/Y in µm")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()
    cfg = load_config(REPO / args.config)
    if args.overwrite:
        cfg.setdefault("outputs", {})["overwrite"] = True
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
        zone_counts = plq.obs.sample_subregion.value_counts().reindex(zones, fill_value=0)
        fig, ax = plt.subplots(figsize=(9.5, 5.2))
        (comp * 100).plot.bar(stacked=True, ax=ax, width=0.68, color=[COLORS[c] for c in comp.columns])
        ax.set_xticklabels([f"{z}\n(n={int(zone_counts[z]):,})" for z in zones], rotation=0, fontsize=9)
        ax.set_ylabel("% of pooled plaque cells", fontsize=10)
        ax.set_ylim(0, 100)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_title("Cell-type composition across author-annotated plaque subregions (Panel 1, descriptive)",
                     fontsize=11, pad=10)
        ax.legend(title="Cell type", fontsize=8, title_fontsize=8.5, frameon=False,
                  bbox_to_anchor=(1.02, 1.0), loc="upper left")
        fig.tight_layout()
        fig.savefig(staged[fig7], dpi=180, bbox_inches="tight")
        plt.close(fig)

        sec = a[a.obs.original_sample == "Panel1_P9_Pl"]
        if sec.n_obs == 0:
            raise ValueError("Panel1_P9_Pl is absent")
        reg = pd.read_csv(region_csv, skiprows=2)
        if not np.isfinite(reg[["X", "Y"]].to_numpy(float)).all():
            raise ValueError("Invalid polygon coordinates")
        fig, ax = plt.subplots(figsize=(9.6, 8.0))
        for ct in CT:
            xy = sec.obsm["spatial"][sec.obs.cell_type.to_numpy() == ct]
            if len(xy):
                ax.scatter(xy[:, 0], xy[:, 1], s=2.2, alpha=0.85, color=COLORS[ct],
                           label=f"{ct} ({len(xy):,})", linewidths=0, rasterized=True)
        for label, group in reg.groupby("Selection"):
            xs = np.append(group.X.to_numpy(float), group.X.iloc[0])
            ys = np.append(group.Y.to_numpy(float), group.Y.iloc[0])
            ax.plot(xs, ys, lw=1.8, color=REGION_COLORS.get(label, "#222222"),
                    label=f"Region: {label}")
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        # 1 mm (1,000 µm) scale bar in lower-left corner
        xmin, xmax = ax.get_xlim()
        ymax, ymin = ax.get_ylim()
        bar_x0 = xmin + 0.04 * (xmax - xmin)
        bar_y = ymax - 0.05 * (ymax - ymin)
        ax.plot([bar_x0, bar_x0 + 1000.0], [bar_y, bar_y], color="#111111", lw=3.0, solid_capstyle="butt")
        ax.text(bar_x0 + 500.0, bar_y - 0.018 * (ymax - ymin), "1,000 µm (1 mm)",
                ha="center", va="bottom", fontsize=9, fontweight="bold", color="#111111")
        ax.set(xlabel="x (µm)", ylabel="y (µm)",
               title=f"Xenium section Panel1_P9_Pl (n={sec.n_obs:,} cells): cell types & pathologist-annotated regions\n"
                     "(NC polygon encloses the inner plaque core; Media lies outside NC)")
        ax.legend(fontsize=8, frameon=True, facecolor="white", framealpha=0.92,
                  bbox_to_anchor=(1.02, 1.0), loc="upper left", markerscale=3.0)
        fig.tight_layout()
        fig.savefig(staged[fig9], dpi=180, bbox_inches="tight")
        plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
