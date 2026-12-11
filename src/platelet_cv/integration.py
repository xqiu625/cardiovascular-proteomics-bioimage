"""Stage 02 — normalize -> HVG -> PCA -> (harmony) -> neighbors -> UMAP. scanpy lazy."""
from __future__ import annotations


def integrate(adata, cfg: dict):
    import scanpy as sc
    ic = cfg.get("integration", {})
    method = ic.get("method", "harmony")
    if method not in {"harmony", "pca"}:
        raise ValueError(f"Unsupported integration method: {method}")
    batch_key = ic.get("batch_key", "sample")
    if batch_key not in adata.obs:
        raise ValueError(f"Missing batch column: {batch_key}")
    n_pcs = int(ic.get("n_pcs", 30))

    seed = int(cfg.get("random_seed", 42))
    sc.pp.filter_genes(adata, min_cells=cfg.get("qc", {}).get("min_cells", 3))
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    n_top = min(2000, len(adata.var))
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top, batch_key=batch_key)
    n_pcs = min(n_pcs, adata.n_obs - 1, int(adata.var["highly_variable"].sum()) - 1)
    if n_pcs < 1:
        raise ValueError("Insufficient cells or variable genes for PCA")
    sc.pp.pca(adata, n_comps=n_pcs, use_highly_variable=True, random_state=seed)

    rep = "X_pca"
    if method == "harmony":
        sc.external.pp.harmony_integrate(adata, batch_key, random_state=seed)
        rep = "X_pca_harmony"
    sc.pp.neighbors(adata, use_rep=rep, random_state=seed)
    sc.tl.umap(adata, random_state=seed)
    adata.uns["integration"] = {"batch_key": batch_key, "rep": rep, "n_pcs": n_pcs}
    return adata
