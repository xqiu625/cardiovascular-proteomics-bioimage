"""Dataset loaders for cardiovascular platelet cohorts (scanpy/anndata imported lazily)."""
from __future__ import annotations
from pathlib import Path


def raw_input_files(dataset_id: str, data_root) -> list[Path]:
    """Return sorted raw input files for `dataset_id` under `data_root`."""
    data_root = Path(data_root)
    if dataset_id in ("SC-MI-GSE269269", "GSE269269"):
        raw_dir = data_root / "raw" / "GSE269269"
        files = sorted(raw_dir.glob("*_matrix.mtx.gz")) + sorted(raw_dir.glob("*_features.tsv.gz")) + sorted(raw_dir.glob("*_barcodes.tsv.gz"))
        if not files:
            raise FileNotFoundError(f"no 10x triplet files under {raw_dir}")
        return sorted(files)
    raise NotImplementedError(f"raw_input_files('{dataset_id}') is not implemented.")


def read_gse269269(raw_dir):
    """Load GSE269269 (acute-MI PBMC, 10x) from per-sample mtx triplets into one AnnData.

    Files are named GSM<id>_<sample>_{barcodes,features,matrix}.{tsv,mtx}.gz in raw_dir.
    Samples PR1-PR5 = plaque-rupture; NPR1-NPR5 = non-plaque-rupture.
    """
    import scanpy as sc          # lazy
    import anndata as ad         # lazy
    raw_dir = Path(raw_dir)
    mtx = sorted(raw_dir.glob("*_matrix.mtx.gz"))
    if not mtx:
        raise FileNotFoundError(f"no *_matrix.mtx.gz under {raw_dir}")
    adatas = []
    for m in mtx:
        prefix = m.name[: -len("matrix.mtx.gz")]          # e.g. 'GSM8311198_PR1_'
        gsm, sample = prefix.rstrip("_").split("_", 1)     # 'GSM8311198', 'PR1'
        a = sc.read_10x_mtx(raw_dir, var_names="gene_symbols", prefix=prefix, cache=False)
        a.obs["gsm"] = gsm
        a.obs["sample"] = sample
        a.obs["condition"] = ("non_plaque_rupture" if sample.upper().startswith("NPR")
                              else "plaque_rupture")
        a.obs_names = [f"{sample}_{bc}" for bc in a.obs_names]   # unique across samples
        adatas.append(a)
    adata = ad.concat(adatas, join="outer")
    adata.var_names_make_unique()
    return adata
