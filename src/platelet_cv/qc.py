"""Platelet single-cell QC + platelet-identity gating.

Pure-numpy helpers (`marker_score`, `platelet_gate`) are unit-testable without scanpy;
`run_qc` wraps them for an AnnData object (scanpy imported lazily).
"""
from __future__ import annotations
from typing import Sequence
import numpy as np


def marker_score(X: np.ndarray, genes: Sequence[str], markers: Sequence[str]) -> np.ndarray:
    """Mean expression across `markers` present in `genes`, per cell (rows of X)."""
    X = np.asarray(X, dtype=float)
    gidx = {g: i for i, g in enumerate(genes)}
    cols = [gidx[m] for m in markers if m in gidx]
    if not cols:
        return np.zeros(X.shape[0])
    return X[:, cols].mean(axis=1)


def platelet_gate(platelet_score: np.ndarray, leukocyte_score: np.ndarray,
                  margin: float = 0.0) -> np.ndarray:
    """Boolean keep-mask: platelet score exceeds leukocyte score by `margin`."""
    return np.asarray(platelet_score) > (np.asarray(leukocyte_score) + margin)


def run_qc(adata, cfg: dict):
    """Apply basic scRNA QC + platelet-identity gating to an AnnData. Returns (adata, summary).

    cfg is the `qc` block of the loaded config. scanpy is imported here so the module
    (and its pure helpers) import cleanly in environments without scanpy.
    """
    import scanpy as sc  # lazy

    qc = cfg.get("qc", cfg)
    n0 = adata.n_obs

    adata.var["mito"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mito"], inplace=True, percent_top=None)
    sc.pp.filter_cells(adata, min_genes=qc.get("min_genes", 200))
    # Keep the feature universe independent of held-out donors; filter genes inside ML folds.
    adata = adata[adata.obs["pct_counts_mito"] <= qc.get("max_pct_mito", 20)].copy()

    def _score(markers):
        cols = [g for g in markers if g in adata.var_names]
        if not cols:
            return np.zeros(adata.n_obs)
        sub = adata[:, cols].X
        sub = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        return np.asarray(sub).mean(axis=1).ravel()
    plt_s = _score(qc.get("platelet_markers", []))
    leu_s = _score(qc.get("leukocyte_markers", []))
    keep = platelet_gate(plt_s, leu_s)
    adata = adata[keep].copy()
    adata.uns["qc_gene_filter"] = "none_per_cell_qc_v2"

    summary = {"n_input": int(n0), "n_after_qc": int(len(keep)),
               "n_platelet_gated": int(keep.sum()),
               "platelet_fraction": float(keep.mean()) if len(keep) else 0.0}
    return adata, summary
