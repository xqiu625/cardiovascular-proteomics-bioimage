"""302038 platelet_cv — reusable code for the platelet single-cell + proteome
cardiovascular series (config, QC, integration, ML, proteome, metrics).

Series follow-up to Qiu et al. 2024, Int. J. Mol. Sci. 25(11):5941
(doi:10.3390/ijms25115941). See repository README and docs/roadmap.md.
"""
from .config import load_config
from .qc import marker_score, platelet_gate, run_qc
from .spatial import composition_features, fit_lda, spatial_stats, read_xenium, ripley_label_envelope
from .integration import integrate
from .cluster import cluster, rank_markers, composition_table
from .ml import cell_features, xgb_group_cv, dnn_group_cv, auc_binary
from .proteome import read_proteome_table, pseudobulk_transcriptome, rna_protein_concordance

__version__ = "0.2.0"
__all__ = ["load_config", "marker_score", "platelet_gate", "run_qc",
           "composition_features", "fit_lda", "spatial_stats", "read_xenium", "ripley_label_envelope",
           "integrate", "cluster", "rank_markers", "composition_table",
           "cell_features", "xgb_group_cv", "dnn_group_cv", "auc_binary",
           "read_proteome_table", "pseudobulk_transcriptome", "rna_protein_concordance"]
