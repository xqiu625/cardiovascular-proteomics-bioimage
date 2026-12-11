# Experiment Log

Append-only. One entry per run: date, stage, config, commit, inputs, key result, artifact path.

- 2026-07-24 — repo scaffold created; no runs yet.
- 2026-07-24 — Registered candidate public datasets in docs/data_sources.md (verified accessions):
  scRNA anchor (IJMS 2024 COVID/sepsis/SLE PBMC set), CV extension GSE269269 (acute MI, MKs captured),
  and MS platelet proteome (Burkhart 2012 ref matrix; PXD045535, PXD058404[embargo]; disease PXD046324
  [paired proteo-transcriptomic], PXD009356/PXD009310 releasate, PXD011582 diabetes). No data downloaded yet.
- 2026-07-24 — Drafted data_contracts.md (GSE269269, Burkhart2012, PXD046324 with [VERIFY] flags).
  Stood up src/platelet_cv (config, qc) + Stage 00 check_env.py + Stage 01 ingest_qc skeleton + submit.sh.
  tests/test_qc.py: 4/4 passing locally (numpy/pyyaml only; scanpy lazy). Stage 01 --dry-run verified.
- 2026-07-24 — Registered optional Aim A5 (spatial/imaging CV arm) in data_sources.md §4:
  image-bearing GSE247238/GSE294291 (Xenium carotid + Baysor seg) & GSE277170/GSE277441 (GeoMx/CosMx
  coronary); matrix-only Kuppe 2022 (MI Visium; images behind EGA) & Kanemaru 2023 (healthy-heart, open AE).
  Added scripts/08_spatial_imaging stub; README/roadmap/pipeline_index updated. Optional; tissue not platelets.
- 2026-07-24 — A5/A6 build-out inspired by Meyer-Bender 2026 (Nat Methods, spatialproteomics).
  Added docs/related_work.md + docs/A5_spatial_imaging_plan.md (severity-vs-spatial-organization + LDA,
  mirroring the lymphoma-grade design). src/platelet_cv/spatial.py (composition_features, fit_lda,
  squidpy spatial_stats wrapper). Stage 08 skeleton (spatialproteomics+squidpy; load_spatial TODO).
  Added [spatial] extra (spatialproteomics/squidpy/spatialdata/cellpose). Registered optional Aim A6
  (phenotyping benchmark; classical vs FM). tests/test_spatial.py added; full suite 6/6 passing.

- 2026-12-11 — Reviewed main b33c1a99f797120234e5689a726fa709265ea1a6. Rechecked retained CSV arithmetic and local figure links. Found section-permutation, preprocessing leakage, Ripley interpretation, overwrite, dependency-failure and provenance problems.
- 2026-12-11 — Corrected implementation and reporting; preserved withdrawn outputs unchanged under archive/pre_review_b33c1a9. Added regression checks and protected output publication with completion manifests. New source hashes distinguish executed code from historical outputs; no old raw-run manifests were fabricated.
- 2026-12-11 — Checked recorded HPCC data/environment path: absent. No replacement 302038 directory found within depth three under /bigdata/godziklab/shared/Xinru or /bigdata/nairlab/shared/XQiu. Local historical checkout also has no raw/processed data. Full corrected cohort runs remain pending.
- 2026-12-11 — Restored raw public inputs locally (GSE269269 10x triplets, PaxDb `9606-PLATELET-integrated.txt`, Zenodo 17526248 Xenium Panel1/Panel2 + region polygons). Upgraded platelet gate to v3 `log1p(CP10K)` + `max` non-platelet filter, fixed PaxDb `#`-header parsing, added donor-level pseudobulk PCA & paired-aware spatial patient summaries (`log2(O/E)` + Wilcoxon/MWU + BH-FDR), seeded Stage 02/03, and executed Stages 01–06 and Stage 08 end-to-end with SHA-256 completion manifests. Rebuilt graphical abstract and full publication figure suite (`fig0`–`fig11`) and updated `README.md` / `case_study/README.md`.
