"""A3 — platelet mass-spec proteome ingest + transcriptome-proteome concordance.

`read_proteome_table` and `rna_protein_concordance` are pure (pandas/scipy);
`pseudobulk_transcriptome` takes an AnnData.
"""
from __future__ import annotations
import numpy as np


def read_proteome_table(path, gene_col: str, value_col: str, sep=None,
                        log: bool = True, agg: str = "max"):
    """Parse a proteome abundance table -> Series(index=gene_symbol, value=abundance)."""
    import pandas as pd
    path = str(path)
    if path.endswith((".xlsx", ".xls")):
        df = pd.read_excel(path)
    else:
        if sep is None:
            sep = "\t" if path.endswith((".tsv", ".txt")) else ","
        df = pd.read_csv(path, sep=sep, comment="#")
    df = df[[gene_col, value_col]].copy()
    df[value_col] = pd.to_numeric(df[value_col], errors="coerce")
    df = df.dropna()
    if not np.isfinite(df[value_col]).all() or (df[value_col] < 0).any():
        raise ValueError("Protein abundances must be finite and nonnegative")
    s = df.groupby(gene_col)[value_col].agg(agg)
    return np.log1p(s) if log else s


def pseudobulk_transcriptome(adata):
    """Mean (log-normalized) expression per gene across cells -> Series(gene->value)."""
    import pandas as pd
    X = adata.X
    mean = np.asarray(X.mean(axis=0)).ravel()
    return pd.Series(mean, index=list(adata.var_names))


def rna_protein_concordance(rna, prot):
    """Align RNA and protein Series by gene symbol; return (merged_df, stats)."""
    import pandas as pd
    from scipy.stats import spearmanr, pearsonr
    common = rna.index.intersection(prot.index)
    m = pd.DataFrame({"rna": rna.loc[common], "protein": prot.loc[common]}).dropna()
    m = m[(m["rna"].notna()) & (m["protein"].notna())]
    if m["rna"].nunique() < 3 or m["protein"].nunique() < 3:
        return m, {"n_genes": int(len(m)), "spearman_r": float("nan"), "pearson_r": float("nan")}
    sr, sp = spearmanr(m["rna"], m["protein"])
    pr, pp = pearsonr(m["rna"], m["protein"])
    m = m.sort_values("protein")
    stats = {"n_genes": int(len(m)), "spearman_r": float(sr), "spearman_p": float(sp),
             "pearson_r": float(pr), "pearson_p": float(pp)}
    return m, stats
