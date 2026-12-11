"""Stage 03 — leiden subpopulations, marker ranking, condition composition.

`composition_table` is pure (testable); leiden/markers use scanpy (lazy).
"""
from __future__ import annotations
from typing import Sequence


def cluster(adata, cfg: dict, key_added: str = "subpop"):
    import scanpy as sc
    res = float(cfg.get("clustering", {}).get("resolution", 0.6))
    seed = int(cfg.get("random_seed", 42))
    sc.tl.leiden(adata, resolution=res, key_added=key_added, random_state=seed)
    return adata


def rank_markers(adata, groupby: str = "subpop", n: int = 25):
    import scanpy as sc
    import pandas as pd
    sc.tl.rank_genes_groups(adata, groupby, method="wilcoxon")
    r = adata.uns["rank_genes_groups"]
    rows = []
    for g in r["names"].dtype.names:
        for i in range(min(n, len(r["names"][g]))):
            rows.append({"cluster": g, "rank": i + 1, "gene": r["names"][g][i],
                         "logfc": float(r["logfoldchanges"][g][i]),
                         "pval_adj": float(r["pvals_adj"][g][i])})
    return pd.DataFrame(rows)


def composition_table(cluster_labels: Sequence, condition_labels: Sequence):
    """condition x subpop fraction table (rows sum to 1)."""
    import pandas as pd
    df = pd.DataFrame({"subpop": list(cluster_labels), "condition": list(condition_labels)})
    ct = df.groupby(["condition", "subpop"]).size().unstack(fill_value=0)
    return ct.div(ct.sum(axis=1), axis=0)
