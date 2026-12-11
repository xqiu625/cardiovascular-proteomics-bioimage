#!/usr/bin/env python
"""Xenium exploration: section-restricted permutations and descriptive contrasts."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

PIXEL_UM = 0.2125
REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))


def spatial_source(dataset_id, cfg, panel):
    if dataset_id != "SP-XENIUM-CAROTID" or panel not in {"Panel1", "Panel2"}:
        raise ValueError("Expected SP-XENIUM-CAROTID and Panel1 or Panel2")
    droot = Path(cfg.get("paths", {}).get("data_root", "data"))
    if not droot.is_absolute():
        droot = REPO / droot
    files = sorted((droot / "raw" / "xenium_carotid").rglob(f"{panel}*final_data.h5ad"))
    if len(files) != 1:
        raise ValueError(f"Expected exactly one {panel} h5ad; found {len(files)} under {droot}")
    return files[0]


def load_spatial(dataset_id, cfg, panel):
    import anndata as ad
    import numpy as np
    a = ad.read_h5ad(spatial_source(dataset_id, cfg, panel))
    a.obsm["spatial"] = a.obs[["x_pixel", "y_pixel"]].to_numpy(float) * PIXEL_UM
    if not np.isfinite(a.obsm["spatial"]).all():
        raise ValueError("Invalid centroid coordinates")
    a.obs["cell_type"] = a.obs["final_high_level_celltype"].astype("category")
    a.obs["original_sample"] = a.obs["original_sample"].astype("category")
    return a


def nhood_zscore(adata, seed=42):
    import pandas as pd
    from platelet_cv import spatial_stats
    a = spatial_stats(adata.copy(), seed=seed)
    cats = list(a.obs["cell_type"].cat.categories)
    return pd.DataFrame(a.uns["cell_type_nhood_enrichment"]["zscore"], index=cats, columns=cats)


def section_nhood_metrics(adata, seed=42):
    """Return (zscore_df, log2_oe_df, obs_df, exp_df) for a single section."""
    import pandas as pd
    from platelet_cv import spatial_stats, nhood_log_oe
    a = spatial_stats(adata.copy(), seed=seed)
    cats = list(a.obs["cell_type"].cat.categories)
    z = pd.DataFrame(a.uns["cell_type_nhood_enrichment"]["zscore"], index=cats, columns=cats)
    log2_oe, obs, exp = nhood_log_oe(a, cluster_key="cell_type")
    return z, log2_oe, obs, exp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/local.yaml")
    ap.add_argument("--dataset", default="SP-XENIUM-CAROTID")
    ap.add_argument("--panel", choices=["Panel1", "Panel2"], default="Panel1")
    ap.add_argument("--group-col", default="condition")
    ap.add_argument("--restrict", default="", help="e.g. condition=Plaque")
    ap.add_argument("--pair", required=True, help="A,B; descriptive delta = B - A")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    from platelet_cv import load_config, patient_group_summary, ripley_label_envelope
    from platelet_cv.outputs import publish_run
    import pandas as pd
    cfg = load_config(REPO / args.config)
    levels = args.pair.split(",")
    if len(levels) != 2 or len(set(levels)) != 2 or "ALL" in levels:
        raise ValueError("--pair must name two distinct observed groups, excluding ALL")
    if args.dry_run:
        print(f"Plan: {args.panel}, {args.group_col}, descriptive {levels[1]} - {levels[0]}")
        return 0
    source = spatial_source(args.dataset, cfg, args.panel)
    adata = load_spatial(args.dataset, cfg, args.panel)
    tag = f"{args.dataset}_{args.panel}"
    if args.restrict:
        rc, rv = args.restrict.split("=", 1)
        adata = adata[adata.obs[rc].astype(str) == rv].copy()
        tag += f"_in_{rv}"
    gc = args.group_col
    tag += f"_{gc}"
    if adata.obs[[gc, "patient", "original_sample", "cell_type"]].isna().any().any():
        raise ValueError("Grouping, patient, section and cell-type metadata must be complete")
    if set(adata.obs[gc].astype(str)) != set(levels):
        raise ValueError("--pair must match the two observed groups; use --restrict first")
    sections = sorted(adata.obs["original_sample"].astype(str).unique())
    for section in sections:
        obs = adata.obs[adata.obs.original_sample.astype(str) == section]
        if obs[gc].nunique() != 1 or obs.patient.nunique() != 1:
            raise ValueError(f"Inconsistent patient/group metadata in {section}")
    top = adata.obs["original_sample"].value_counts().idxmax()
    resdir = Path(__file__).resolve().parents[1] / "results"
    outputs = {"composition": resdir / f"{tag}_composition.csv",
               "section_composition": resdir / f"{tag}_composition_by_section.csv",
               "patient_composition": resdir / f"{tag}_patient_composition_summary.csv",
               "section_z": resdir / f"{tag}_nhood_by_section.csv",
               "patient_nhood": resdir / f"{tag}_patient_nhood_log2oe_summary.csv",
               "delta": resdir / f"{tag}_descriptive_delta_{levels[1]}_minus_{levels[0]}.csv",
               "ripley": resdir / f"{tag}_ripley_label_envelope_{top}.csv"}
    for scope in ["ALL"] + levels:
        outputs[scope] = resdir / f"{tag}_nhood_z_{scope}.csv"
    seed = cfg.get("random_seed", 42)
    with publish_run(outputs.values(), cfg, [source], resdir / f"{tag}.manifest.json") as staged:
        comp = pd.crosstab(adata.obs[gc].astype(str), adata.obs.cell_type.astype(str), normalize="index")
        comp.to_csv(staged[outputs["composition"]])
        section_comp = pd.crosstab(adata.obs.original_sample.astype(str), adata.obs.cell_type.astype(str), normalize="index")
        meta = adata.obs.groupby("original_sample", observed=True).agg(
            patient=("patient", "first"), group=(gc, "first"), n_cells=(gc, "size"))
        meta.index = meta.index.astype(str)
        sec_comp_full = meta.join(section_comp)
        sec_comp_full.to_csv(staged[outputs["section_composition"]])
        # Patient-level composition summary (averaging sections within each patient/group first)
        ct_cols = list(section_comp.columns)
        pat_comp = sec_comp_full.groupby(["patient", "group"], observed=True)[ct_cols].mean().reset_index()
        pat_comp_long = pat_comp.melt(id_vars=["patient", "group"], var_name="cell_type", value_name="fraction")
        patient_group_summary(pat_comp_long, "fraction", "group", levels[0], levels[1], ["cell_type"]).to_csv(
            staged[outputs["patient_composition"]], index=False)
        zs = {}
        for scope in ["ALL"] + levels:
            sub = adata if scope == "ALL" else adata[adata.obs[gc].astype(str) == scope].copy()
            zs[scope] = nhood_zscore(sub, seed)
            zs[scope].to_csv(staged[outputs[scope]])
        common = zs[levels[0]].index.intersection(zs[levels[1]].index)
        delta = zs[levels[1]].loc[common, common] - zs[levels[0]].loc[common, common]
        delta.to_csv(staged[outputs["delta"]])
        section_rows = []
        for section in sections:
            sub = adata[adata.obs.original_sample.astype(str) == section].copy()
            if sub.obs.cell_type.nunique() < 2:
                raise ValueError(f"Cannot estimate section enrichment for {section}: fewer than two types")
            z, log2_oe, obs_e, exp_e = section_nhood_metrics(sub, seed)
            rows = z.rename_axis("type_a").reset_index().melt(id_vars="type_a", var_name="type_b", value_name="zscore")
            rows["log2_oe"] = log2_oe.rename_axis("type_a").reset_index().melt(id_vars="type_a", var_name="type_b", value_name="v")["v"].to_numpy()
            rows["obs_edges"] = obs_e.rename_axis("type_a").reset_index().melt(id_vars="type_a", var_name="type_b", value_name="v")["v"].to_numpy()
            rows["exp_edges"] = exp_e.rename_axis("type_a").reset_index().melt(id_vars="type_a", var_name="type_b", value_name="v")["v"].to_numpy()
            rows["section"], rows["patient"], rows["group"], rows["n_cells"] = (
                section, sub.obs.patient.iloc[0], sub.obs[gc].iloc[0], sub.n_obs)
            section_rows.append(rows)
        sec_nhood_df = pd.concat(section_rows, ignore_index=True)
        sec_nhood_df.to_csv(staged[outputs["section_z"]], index=False)
        pat_nhood = sec_nhood_df.groupby(["patient", "group", "type_a", "type_b"], observed=True)["log2_oe"].mean().reset_index()
        patient_group_summary(pat_nhood, "log2_oe", "group", levels[0], levels[1], ["type_a", "type_b"]).to_csv(
            staged[outputs["patient_nhood"]], index=False)
        sec = adata[adata.obs.original_sample == top]
        ripley_label_envelope(sec.obsm["spatial"], sec.obs.cell_type.to_numpy(), seed=seed).to_csv(
            staged[outputs["ripley"]], index=False)
    print(f"Wrote {tag}: section-restricted & patient-level outputs; pooled delta z remains descriptive.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
