#!/usr/bin/env python
"""Render retained descriptive tables; corrected spatial plots require a verified run."""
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
from platelet_cv import load_config
from platelet_cv.outputs import publish_run, verify_manifest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()
    cfg = load_config(REPO / args.config)
    if args.overwrite:
        cfg.setdefault("outputs", {})["overwrite"] = True
    s6, s8 = REPO / "scripts/06_transcriptome_proteome/results", REPO / "scripts/08_spatial_imaging/results"
    out = REPO / "case_study/figures"
    comp_file = s8 / "SP-XENIUM-CAROTID_Panel1_condition_composition.csv"
    rp_file = s6 / "SC-MI-GSE269269_rna_protein.csv"
    stats_file = s6 / "SC-MI-GSE269269_concordance_stats.csv"
    fig1, fig3 = out / "fig1_composition_condition.png", out / "fig3_rna_protein_concordance.png"
    with publish_run([fig1, fig3], cfg, [comp_file, rp_file, stats_file], out / "descriptive.manifest.json") as staged:
        comp = pd.read_csv(comp_file, index_col=0)
        ax = (comp.T * 100).plot.bar(figsize=(9, 5), color=["#4C72B0", "#C44E52"])
        ax.set(ylabel="% of pooled cells", title="Panel1 composition: descriptive pooled-cell proportions")
        ax.tick_params(axis="x", labelrotation=35, labelsize=8)
        ax.figure.tight_layout(); ax.figure.savefig(staged[fig1], dpi=150); plt.close(ax.figure)
        rp = pd.read_csv(rp_file, index_col=0)
        from platelet_cv import rna_protein_concordance
        _, stats = rna_protein_concordance(rp.rna, rp.protein)
        fig, ax = plt.subplots(figsize=(6, 5))
        hb = ax.hexbin(rp.rna, rp.protein, gridsize=45, bins="log", cmap="viridis", mincnt=1)
        fig.colorbar(hb, ax=ax, label="Genes per hexagon (log color scale)")
        ax.set(xlabel="Mean log1p-normalized RNA expression", ylabel="ln(1 + protein abundance in ppm)",
               title=f"Unmatched reference concordance: ρ={stats['spearman_r']:.3f}, r={stats['pearson_r']:.3f}")
        fig.tight_layout(); fig.savefig(staged[fig3], dpi=150); plt.close(fig)
    tag = "SP-XENIUM-CAROTID_Panel1_condition"
    spatial_manifest = s8 / f"{tag}.manifest.json"
    if spatial_manifest.exists():
        record = verify_manifest(spatial_manifest)
        rip_files = list(s8.glob(f"{tag}_ripley_label_envelope_*.csv"))
        delta_file = s8 / f"{tag}_descriptive_delta_Plaque_minus_Control.csv"
        if len(rip_files) != 1 or any(str(p.relative_to(REPO)) not in record["outputs_sha256"] for p in [delta_file, *rip_files]):
            raise ValueError("Spatial plot inputs must belong to the verified run")
        fig2, fig5 = out / "fig2_descriptive_delta.png", out / "fig5_ripley_label_envelope.png"
        with publish_run([fig2, fig5], cfg, [spatial_manifest, delta_file, rip_files[0]], out / "spatial_plots.manifest.json") as staged:
            delta = pd.read_csv(delta_file, index_col=0)
            fig, ax = plt.subplots(figsize=(7, 6))
            v = np.nanmax(np.abs(delta.to_numpy()))
            im = ax.imshow(delta, cmap="RdBu_r", vmin=-v, vmax=v)
            ax.set_xticks(range(len(delta)), delta.columns, rotation=90, fontsize=7)
            ax.set_yticks(range(len(delta)), delta.index, fontsize=7)
            ax.set_title("Descriptive pooled Δz: Plaque − Control\nNot a patient-level effect estimate")
            fig.colorbar(im, ax=ax); fig.tight_layout(); fig.savefig(staged[fig2], dpi=150); plt.close(fig)
            rip = pd.read_csv(rip_files[0]); types = sorted(rip.cell_type.unique())
            fig, axes = plt.subplots(len(types), 1, figsize=(7, 2.4 * len(types)), squeeze=False)
            for ax, ct in zip(axes.ravel(), types):
                data = rip[rip.cell_type == ct]
                ax.fill_between(data.radius_um, data.label_null_low, data.label_null_high, alpha=.25, label="95% pointwise random-label envelope")
                ax.plot(data.radius_um, data.L_minus_r, label=ct)
                ax.set(xlabel="Radius (µm)", ylabel="L − r (µm)"); ax.legend(fontsize=7)
            fig.suptitle("Single-section, uncorrected L − r; compare with label envelope, not zero")
            fig.tight_layout(); fig.savefig(staged[fig5], dpi=150); plt.close(fig)
    else:
        print("No corrected spatial manifest: only retained descriptive figures were rebuilt.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
