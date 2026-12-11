"""Platelet single-cell QC + platelet-identity gating.

Pure-numpy helpers (`marker_score`, `platelet_gate`) are unit-testable without scanpy;
`run_qc` wraps them for an AnnData object (scanpy imported lazily).
"""
from __future__ import annotations
from typing import Sequence
import numpy as np


def marker_score(X: np.ndarray, genes: Sequence[str], markers: Sequence[str], agg: str = "mean") -> np.ndarray:
    """Aggregate expression (`mean` or `max`) across `markers` present in `genes`, per cell."""
    X = np.asarray(X, dtype=float)
    gidx = {g: i for i, g in enumerate(genes)}
    cols = [gidx[m] for m in markers if m in gidx]
    if not cols:
        return np.zeros(X.shape[0])
    if agg == "max":
        return X[:, cols].max(axis=1)
    if agg == "mean":
        return X[:, cols].mean(axis=1)
    raise ValueError(f"Unsupported marker aggregation: {agg}")


def platelet_gate(platelet_score: np.ndarray, leukocyte_score: np.ndarray,
                  margin: float = 0.0, min_platelet: float = 0.0,
                  max_leukocyte: float | None = None,
                  platelet_n_markers: np.ndarray | None = None,
                  min_markers: int = 0) -> np.ndarray:
    """Boolean keep-mask requiring platelet enrichment above non-platelet contaminants."""
    plt_s = np.asarray(platelet_score, dtype=float)
    leu_s = np.asarray(leukocyte_score, dtype=float)
    keep = (plt_s > (leu_s + margin)) & (plt_s >= min_platelet)
    if max_leukocyte is not None:
        keep &= (leu_s <= max_leukocyte)
    if platelet_n_markers is not None and min_markers > 0:
        keep &= (np.asarray(platelet_n_markers) >= min_markers)
    return keep


def run_qc(adata, cfg: dict):
    """Apply strictly per-cell scRNA QC + normalized platelet-identity gating.

    Computes per-cell log1p(CP10K) scores on the fly without modifying raw counts in
    `adata.X`, preserving raw counts and the full feature universe for Stage 04 ML.
    Returns (adata, summary, diagnostics_df).
    """
    import pandas as pd
    import scanpy as sc  # lazy

    qc = cfg.get("qc", cfg)
    n0 = adata.n_obs

    adata.var["mito"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mito"], inplace=True, percent_top=None)
    sc.pp.filter_cells(adata, min_genes=qc.get("min_genes", 100))
    # Keep the feature universe independent of held-out donors; filter genes inside ML folds.
    adata = adata[adata.obs["pct_counts_mito"] <= qc.get("max_pct_mito", 20)].copy()

    totals = np.asarray(adata.X.sum(axis=1)).ravel().astype(float)
    scale = (1e4 / np.maximum(totals, 1.0))[:, None]

    def _norm_matrix(markers):
        cols = [g for g in markers if g in adata.var_names]
        if not cols:
            return np.zeros((adata.n_obs, 0), dtype=float)
        sub = adata[:, cols].X
        arr = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        return np.log1p(np.asarray(arr, dtype=float) * scale)

    P = _norm_matrix(qc.get("platelet_markers", []))
    L = _norm_matrix(qc.get("leukocyte_markers", []))
    plt_s = P.mean(axis=1) if P.shape[1] else np.zeros(adata.n_obs)
    plt_n = (P > 0).sum(axis=1) if P.shape[1] else np.zeros(adata.n_obs, dtype=int)
    # Use MAX across mutually exclusive non-platelet lineage markers (T/B/NK/Mono/RBC/Baso)
    # so single-lineage contaminants cannot be diluted by averaging across unrelated lineages.
    leu_max = L.max(axis=1) if L.shape[1] else np.zeros(adata.n_obs)

    keep = platelet_gate(
        plt_s, leu_max,
        margin=float(qc.get("gate_margin", 0.5)),
        min_platelet=float(qc.get("min_platelet_score", 2.0)),
        max_leukocyte=qc.get("max_non_platelet_score", 3.5),
        platelet_n_markers=plt_n,
        min_markers=int(qc.get("min_platelet_markers", 3)),
    )

    adata.obs["platelet_score"] = plt_s
    adata.obs["non_platelet_max"] = leu_max
    adata.obs["platelet_n_markers"] = plt_n
    adata.obs["passed_platelet_gate"] = keep

    diag_cols = ["platelet_score", "non_platelet_max", "platelet_n_markers",
                 "n_genes_by_counts", "pct_counts_mito", "passed_platelet_gate"]
    for extra in ("sample", "condition"):
        if extra in adata.obs:
            diag_cols.insert(0, extra)
    diagnostics = adata.obs[diag_cols].copy()

    adata = adata[keep].copy()
    adata.uns["qc_gene_filter"] = "none_per_cell_qc_v2"
    adata.uns["qc_gate_version"] = "norm_log1p_max_nonplatelet_v3"

    summary = {"n_input": int(n0), "n_after_qc": int(len(keep)),
               "n_platelet_gated": int(keep.sum()),
               "platelet_fraction": float(keep.mean()) if len(keep) else 0.0}
    return adata, summary, diagnostics
