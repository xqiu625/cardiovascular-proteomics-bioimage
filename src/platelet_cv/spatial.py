"""A5 spatial/imaging helpers.

Pure, testable feature-engineering (`composition_features`) + a thin LDA wrapper
(`fit_lda`, sklearn). Segmentation and spatial statistics are delegated to
spatialproteomics / squidpy in the Stage 08 orchestrator (imported lazily there),
so this module stays importable without those heavy deps.
"""
from __future__ import annotations
from typing import Sequence
import numpy as np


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


def spatial_stats(adata, cluster_key: str = "cell_type", radius: float = 70.0):
    """squidpy neighborhood enrichment + Ripley's K on a spatial AnnData (lazy import).

    Returns the AnnData with squidpy results in .uns. Delegates all spatial math to squidpy
    so this project does not re-implement it (see docs/related_work.md).
    """
    import squidpy as sq  # lazy

    sq.gr.spatial_neighbors(adata, coord_type="generic", radius=radius)
    sq.gr.nhood_enrichment(adata, cluster_key=cluster_key)
    sq.gr.ripley(adata, cluster_key=cluster_key, mode="L")
    return adata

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

