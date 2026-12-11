"""A3 — platelet mass-spec proteome ingest + transcriptome-proteome concordance.

`read_proteome_table` and `rna_protein_concordance` are pure (pandas/scipy);
`pseudobulk_transcriptome` takes an AnnData.
"""
from __future__ import annotations
import numpy as np


def read_proteome_table(path, gene_col: str, value_col: str, sep=None,
                        log: bool = True, agg: str = "max"):
    """Parse a proteome abundance table -> Series(index=gene_symbol, value=abundance).

    Handles standard tables as well as PaxDb-style files where metadata lines start
    with `#` and the column header itself may be prefixed with `#` (e.g. `#gene_name\\t...`).
    """
    from pathlib import Path
    import pandas as pd
    path_str = str(path)
    if path_str.endswith((".xlsx", ".xls")):
        df = pd.read_excel(path_str)
    else:
        if sep is None:
            sep = "\t" if path_str.endswith((".tsv", ".txt")) else ","
        header_names = None
        with Path(path_str).open("r", encoding="utf-8", errors="replace") as fh:
            last_comment = None
            for raw_line in fh:
                stripped = raw_line.strip()
                if not stripped:
                    continue
                if stripped.startswith("#"):
                    last_comment = stripped.lstrip("#").strip()
                else:
                    first_data = [c.strip() for c in stripped.split(sep)]
                    if gene_col not in first_data and last_comment is not None:
                        cand = [c.strip() for c in last_comment.split(sep)]
                        if gene_col in cand and value_col in cand:
                            header_names = cand
                    break
        if header_names is not None:
            df = pd.read_csv(path_str, sep=sep, comment="#", header=None, names=header_names)
        else:
            df = pd.read_csv(path_str, sep=sep, comment="#")
    df = df[[gene_col, value_col]].copy()
    df[gene_col] = df[gene_col].astype(str).str.strip()
    df[value_col] = pd.to_numeric(df[value_col], errors="coerce")
    df = df.dropna()
    if not np.isfinite(df[value_col]).all() or (df[value_col] < 0).any():
        raise ValueError("Protein abundances must be finite and nonnegative")
    s = df.groupby(gene_col)[value_col].agg(agg)
    return np.log1p(s) if log else s


def pseudobulk_transcriptome(adata, donor_key: str | None = None):
    """Mean (log-normalized) expression per gene across cells (or equally weighted donors)."""
    import pandas as pd
    if donor_key is None:
        X = adata.X
        mean = np.asarray(X.mean(axis=0)).ravel()
        return pd.Series(mean, index=list(adata.var_names))
    if donor_key not in adata.obs:
        raise ValueError(f"Missing donor column: {donor_key}")
    donor_means = []
    for _, idx in adata.obs.groupby(donor_key, observed=True).indices.items():
        sub = adata.X[idx]
        donor_means.append(np.asarray(sub.mean(axis=0)).ravel())
    mean = np.mean(donor_means, axis=0)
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
