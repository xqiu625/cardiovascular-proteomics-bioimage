"""Stage 02 — normalize -> HVG -> PCA -> (harmony) -> neighbors -> UMAP. scanpy lazy."""
from __future__ import annotations


def integrate(adata, cfg: dict):
    import scanpy as sc
    ic = cfg.get("integration", {})
    batch_key = ic.get("batch_key", "sample")
    if batch_key not in adata.obs:
        batch_key = "sample" if "sample" in adata.obs else None
    n_pcs = int(ic.get("n_pcs", 30))

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    try:
        sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key=batch_key)
    except Exception:
        sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    sc.pp.pca(adata, n_comps=min(n_pcs, adata.n_obs - 1), use_highly_variable=True)

    rep = "X_pca"
    if ic.get("method", "harmony") == "harmony" and batch_key is not None:
        try:
            sc.external.pp.harmony_integrate(adata, batch_key)
            rep = "X_pca_harmony"
        except Exception as e:  # noqa: BLE001
            print(f"  [integrate] harmony unavailable ({type(e).__name__}); using raw PCA")
    sc.pp.neighbors(adata, use_rep=rep)
    sc.tl.umap(adata)
    adata.uns["integration"] = {"batch_key": batch_key, "rep": rep, "n_pcs": n_pcs}
    return adata
