"""platelet_cv — reusable analysis library for platelet multi-omics and
cardiovascular spatial statistics.

Follow-up to Qiu et al. 2024, Int. J. Mol. Sci. 25(11):5941
(doi:10.3390/ijms25115941).
"""
from .config import load_config
from .qc import marker_score, platelet_gate, run_qc
from .spatial import (composition_features, fit_lda, spatial_stats, nhood_log_oe,
                      bh_fdr, patient_group_summary,
                      read_xenium, ripley_label_envelope)
from .integration import integrate
from .cluster import cluster, rank_markers, composition_table
from .ml import cell_features, xgb_group_cv, dnn_group_cv, pseudobulk_logreg_cv, auc_binary
from .proteome import read_proteome_table, pseudobulk_transcriptome, rna_protein_concordance

__version__ = "0.3.0"
__all__ = ["load_config", "marker_score", "platelet_gate", "run_qc",
           "composition_features", "fit_lda", "spatial_stats", "nhood_log_oe",
           "bh_fdr", "patient_group_summary",
           "read_xenium", "ripley_label_envelope",
           "integrate", "cluster", "rank_markers", "composition_table",
           "cell_features", "xgb_group_cv", "dnn_group_cv", "pseudobulk_logreg_cv", "auc_binary",
           "read_proteome_table", "pseudobulk_transcriptome", "rna_protein_concordance"]
