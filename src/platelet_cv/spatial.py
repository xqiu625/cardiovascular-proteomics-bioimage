"""Spatial composition, section-restricted enrichment and conditional label envelopes."""
from __future__ import annotations
from typing import TYPE_CHECKING, Sequence
import numpy as np

if TYPE_CHECKING:
    import pandas as pd


def composition_features(cell_types: Sequence[str], sample_ids: Sequence[str]) -> pd.DataFrame:
    """Per-sample cell-type composition (fractions). rows=sample, cols=cell type.

    The base 'features' vector for the severity-classification design (mirrors
    Meyer-Bender 2026: cell-type abundances as the first LDA input).
    """
    import pandas as pd  # lazy
    df = pd.DataFrame({"sample": list(sample_ids), "ct": list(cell_types)})
    counts = df.groupby(["sample", "ct"]).size().unstack(fill_value=0)
    frac = counts.div(counts.sum(axis=1), axis=0)
    return frac


def fit_lda(features: pd.DataFrame, labels: Sequence[str], n_components: int | None = None):
    """Fit LinearDiscriminantAnalysis on a sample x feature matrix. Returns (model, transformed)."""
    from sklearn.discriminant_analysis import LinearDiscriminantAnalysis  # lazy

    X = np.asarray(features.values, dtype=float)
    y = np.asarray(labels)
    lda = LinearDiscriminantAnalysis(n_components=n_components)
    Z = lda.fit_transform(X, y)
    return lda, Z


def spatial_stats(adata, cluster_key="cell_type", library_key="original_sample", seed=42):
    """Delaunay graph and label permutations both respect section boundaries."""
    import squidpy as sq  # lazy
    if adata.obs[[cluster_key, library_key]].isna().any().any():
        raise ValueError("Cell types and section identifiers must be complete")
    coords = np.asarray(adata.obsm["spatial"])
    if coords.shape != (adata.n_obs, 2) or not np.isfinite(coords).all():
        raise ValueError("Spatial coordinates must be finite 2D centroids")
    adata.obs[cluster_key] = adata.obs[cluster_key].astype("category").cat.remove_unused_categories()
    adata.obs[library_key] = adata.obs[library_key].astype("category").cat.remove_unused_categories()
    sq.gr.spatial_neighbors(adata, library_key=library_key, coord_type="generic", delaunay=True)
    sq.gr.nhood_enrichment(adata, cluster_key=cluster_key, library_key=library_key,
                           seed=seed, n_jobs=1, show_progress_bar=False)
    return adata


def nhood_log_oe(adata, cluster_key="cell_type", pseudocount: float = 1.0):
    """Size-invariant log2 observed/expected edge enrichment for one section.

    Uses the observed directed adjacency edge counts `O_ab` from Squidpy's
    `nhood_enrichment` and exact analytical random-labeling expectations
    `E_ab = E_tot * n_a * n_b / (N * (N - 1))` (and `n_a * (n_a - 1)` for `a == b`).
    Returns (log2_oe_df, obs_df, exp_df).
    """
    import pandas as pd
    cats = list(adata.obs[cluster_key].cat.categories)
    obs = np.asarray(adata.uns[f"{cluster_key}_nhood_enrichment"]["count"], dtype=float)
    n_total = int(adata.n_obs)
    if n_total < 2:
        raise ValueError("At least two cells are required to compute expected edges")
    counts = np.array([(adata.obs[cluster_key] == c).sum() for c in cats], dtype=float)
    e_tot = float(obs.sum())
    exp = np.outer(counts, counts)
    np.fill_diagonal(exp, counts * np.maximum(counts - 1.0, 0.0))
    exp = exp * (e_tot / (n_total * (n_total - 1)))
    if e_tot <= 0 and pseudocount <= 0:
        log2_oe = np.full_like(obs, np.nan, dtype=float)
    else:
        log2_oe = np.log2((obs + pseudocount) / (exp + pseudocount))
    return (pd.DataFrame(log2_oe, index=cats, columns=cats),
            pd.DataFrame(obs, index=cats, columns=cats),
            pd.DataFrame(exp, index=cats, columns=cats))


def bh_fdr(pvals) -> np.ndarray:
    """Benjamini-Hochberg FDR q-values preserving NaN entries."""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan, dtype=float)
    valid = np.isfinite(p)
    m = int(valid.sum())
    if m == 0:
        return q
    pv = p[valid]
    order = np.argsort(pv, kind="mergesort")
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=float)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty_like(pv)
    out[order] = adj
    q[valid] = out
    return q


def patient_group_summary(df, value_col: str, group_col: str, level_a: str, level_b: str,
                          id_cols: Sequence[str], patient_col: str = "patient"):
    """Summarize patient-level group contrasts with paired-design awareness and BH-FDR.

    When patients appear in both groups (e.g., paired Control/Plaque sections from the same
    patients), reports the paired patient count, median paired difference, and Wilcoxon
    signed-rank p-value (when >=4 paired patients with non-zero diffs), alongside the full-group
    Mann-Whitney U test (flagged via `is_partially_paired`) and BH-FDR q-values.
    """
    import pandas as pd
    from scipy.stats import mannwhitneyu, wilcoxon

    rows = []
    for keys, grp in df.groupby(list(id_cols), observed=True):
        if not isinstance(keys, tuple):
            keys = (keys,)
        ga = grp.loc[grp[group_col].astype(str) == level_a, [patient_col, value_col]].dropna()
        gb = grp.loc[grp[group_col].astype(str) == level_b, [patient_col, value_col]].dropna()
        va = ga[value_col].to_numpy(float)
        vb = gb[value_col].to_numpy(float)
        if len(va) >= 2 and len(vb) >= 2:
            stat, pval = mannwhitneyu(vb, va, alternative="two-sided")
        else:
            stat, pval = float("nan"), float("nan")
        paired = ga.merge(gb, on=patient_col, suffixes=("_a", "_b"))
        n_paired = int(len(paired))
        if n_paired > 0:
            pdiff = paired[f"{value_col}_b"].to_numpy(float) - paired[f"{value_col}_a"].to_numpy(float)
            paired_med_diff = float(np.median(pdiff))
            if n_paired >= 4 and np.any(pdiff != 0):
                try:
                    _, wilc_p = wilcoxon(pdiff, alternative="two-sided")
                    wilc_p = float(wilc_p)
                except ValueError:
                    wilc_p = float("nan")
            else:
                wilc_p = float("nan")
        else:
            paired_med_diff = float("nan")
            wilc_p = float("nan")
        row = dict(zip(id_cols, keys))
        row.update({
            f"n_{level_a}": int(len(va)),
            f"n_{level_b}": int(len(vb)),
            "n_paired_patients": n_paired,
            "is_partially_paired": bool(n_paired > 0),
            f"median_{level_a}": float(np.median(va)) if len(va) else float("nan"),
            f"median_{level_b}": float(np.median(vb)) if len(vb) else float("nan"),
            f"mean_{level_a}": float(np.mean(va)) if len(va) else float("nan"),
            f"mean_{level_b}": float(np.mean(vb)) if len(vb) else float("nan"),
            f"median_diff_{level_b}_minus_{level_a}": (
                float(np.median(vb) - np.median(va)) if len(va) and len(vb) else float("nan")
            ),
            f"paired_median_diff_{level_b}_minus_{level_a}": paired_med_diff,
            "wilcoxon_paired_p": wilc_p,
            "mwu_u": float(stat),
            "mwu_p": float(pval),
        })
        rows.append(row)
    out = pd.DataFrame(rows)
    if not out.empty:
        out["wilcoxon_paired_q_bh"] = bh_fdr(out["wilcoxon_paired_p"].to_numpy())
        out["mwu_q_bh"] = bh_fdr(out["mwu_p"].to_numpy())
    return out


def ripley_label_envelope(coords, labels, n_simulations=99, seed=42):
    """Type-normalized L-r with a pointwise random-label envelope on one section.

    Window = convex hull of all observed centroids. No edge correction is applied;
    observed and random-label curves use the same window and number of each type.
    This conditions on tissue geometry, and is not a CSR test or a condition contrast.
    """
    import pandas as pd
    from scipy.spatial import ConvexHull, cKDTree
    coords, labels = np.asarray(coords, dtype=float), np.asarray(labels)
    if coords.shape != (len(labels), 2) or not np.isfinite(coords).all() or pd.isna(labels).any():
        raise ValueError("Complete labels and finite 2D coordinates are required")
    if len(coords) < 4 or n_simulations < 20:
        raise ValueError("At least four cells and 20 simulations are required")
    area = ConvexHull(coords).volume
    radii = np.linspace(0, np.sqrt(area) / 4, 30)
    rng = np.random.default_rng(seed)
    rows = []
    def curve(points):
        n = len(points)
        tree = cKDTree(points)
        pairs = tree.count_neighbors(tree, radii) - n
        return np.sqrt(area * pairs / (n * (n - 1)) / np.pi) - radii
    for label in sorted(set(labels)):
        points = coords[labels == label]
        if len(points) < 2:
            continue
        observed = curve(points)
        simulations = np.array([curve(coords[rng.choice(len(coords), len(points), replace=False)])
                                for _ in range(n_simulations)])
        lower, upper = np.quantile(simulations, [0.025, 0.975], axis=0)
        rows.append(pd.DataFrame({"cell_type": label, "n_cells": len(points), "radius_um": radii,
                                  "L_minus_r": observed, "label_null_low": lower,
                                  "label_null_high": upper, "window_area_um2": area}))
    if not rows:
        raise ValueError("No cell type has at least two cells")
    return pd.concat(rows, ignore_index=True)

def read_xenium(path, cluster_key: str = "cell_type"):
    """Load a Xenium section into a spatial AnnData (obsm['spatial'] = x,y).

    Handles: a saved .h5ad (with spatial in obsm/obs), a 10x Xenium output dir
    (cell_feature_matrix[.h5|/] + cells.{parquet,csv[.gz]}), or an mtx dir. Finalized
    once the downloaded file layout is confirmed (docs/data_contracts.md).
    """
    import scanpy as sc
    import pandas as pd
    import numpy as np
    from pathlib import Path
    path = Path(path)
    if path.suffix == ".h5ad":
        return sc.read_h5ad(path)
    if (path / "cell_feature_matrix.h5").exists():
        adata = sc.read_10x_h5(path / "cell_feature_matrix.h5")
    elif (path / "cell_feature_matrix").exists():
        adata = sc.read_10x_mtx(path / "cell_feature_matrix")
    else:
        raise FileNotFoundError(f"no cell_feature_matrix[.h5|/] or .h5ad under {path}")
    adata.var_names_make_unique()
    for fn in ("cells.parquet", "cells.csv.gz", "cells.csv"):
        f = path / fn
        if f.exists():
            cells = pd.read_parquet(f) if fn.endswith("parquet") else pd.read_csv(f)
            cells = cells.set_index(cells.columns[0])
            adata.obs = adata.obs.join(cells, how="left")
            xc = next((c for c in cells.columns if c.lower() in ("x_centroid", "x", "center_x")), None)
            yc = next((c for c in cells.columns if c.lower() in ("y_centroid", "y", "center_y")), None)
            if xc and yc:
                adata.obsm["spatial"] = adata.obs[[xc, yc]].to_numpy(float)
            break
    return adata

