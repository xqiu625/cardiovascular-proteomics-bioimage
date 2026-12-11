# Pipeline index

| Stage | Current implementation | Evidence status |
|---|---|---|
| 00 | Dependency and data-root check | Local check available |
| 01 | GSE269269 per-cell QC, no pooled gene filter | Corrected cohort rerun pending |
| 02 | HVG/PCA and explicit Harmony or PCA | Fails if requested method fails; rerun pending |
| 03 | Leiden, marker ranking and pooled composition | Historical exploratory outputs; rerun pending |
| 04 | PR/NPR classification from Stage 01 raw counts; training-fold features | Legacy AUC withdrawn; new cohort results pending |
| 05 | Nonnegative abundance-table ingest, comments ignored, log1p | Retained 7,931-row table has no original raw manifest |
| 06 | Mean log-normalized RNA vs reference protein concordance | Retained 6,902-gene table arithmetic verified |
| 07 | Target prioritization | Not implemented; future work |
| 08 | Section-restricted permutations, section outputs, descriptive Δz, random-label L−r envelope | Corrected cohort reruns pending; historical compositions retained |
| 08 regions | Configurable input path; supplied region composition/overlay | Historical descriptive figures retained; NC gradient withdrawn |
| 99 | Retained-artifact, manifest, result arithmetic and link checks | `make audit` |

All scientific writers use protected publication and completion manifests. See [reproduce.md](reproduce.md) for commands and the limits of current evidence. A completed script implementation is not evidence that its full-data rerun has completed.
