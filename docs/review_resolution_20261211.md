# Resolution of the December 2026 review

Reviewed baseline: `b33c1a99f797120234e5689a726fa709265ea1a6`.

| Finding | Change | Check / remaining boundary |
|---|---|---|
| 1. Cross-section label permutations | Shared spatial helper passes the same section key to graph construction and enrichment; Stage 08 uses it for all scopes | Regression checks both calls; full Squidpy cohort rerun pending |
| 2. Preprocessing leakage | QC preserves the feature universe; Stage 04 consumes raw QC counts and learns gene selection/PCA/scaling within donor folds | Held-out-cell perturbations leave training genes, PCA and training scores unchanged; donor folds checked |
| 3. Ripley interpretation | Type-count denominator, common window, L−r and conditional random-label envelope replace the old raw output | Direct pair-distance calculation and coordinate-scale invariance checked; no CSR/edge-correction claim |
| 4. Pooled Δz overinterpretation | Contrast names/captions explicitly descriptive; section-level metadata, composition and z outputs added; disease-effect language withdrawn | Patient-level effect inference is not implemented or claimed |
| 5. Overwrite flag ignored | Shared protected staging, exclusive locks, atomic per-file publication and completion receipt; downstream stages verify upstream receipts | Existing output, writer failure, concurrent writer, changed input/output, wrong receipt and relative path cases tested |
| 6. Harmony fallback | Requested method failures propagate; unsupported names rejected; harmonypy explicitly declared | ImportError must abort, explicit PCA remains available |
| 7. Double-log protein axis | Overview uses the stored log1p abundance directly, accurate axis labels, no cross-unit identity line | Descriptive figure generation executed and overview visually inspected |
| 8. Claims exceed evidence | PR/NPR endpoint and cell-level metric explained; adjacent-section shared-gene design and supplied histology disclosed; tied-rank definition corrected | README, case study and claim ledger aligned; old inference outputs preserved as withdrawn |
| 9. Missing reproducibility | Real stage submission commands, configurable region input, populated status/contracts/ledger, checksum snapshot, manifests and audit target | CLI help, Python/shell syntax, report generation and artifact/link audit executed; original raw-run provenance unavailable |

Validation used local Python 3.12 with installed NumPy/pandas/SciPy/scikit-learn/Matplotlib and existing pytest/PyYAML from `/private/tmp/302037-maintenance-deps`. The regression suite passed **26 tests without skips**. Stage smoke checks use a real protein table and temporary files; unavailable AnnData/Scanpy/Squidpy calls are replaced with explicit contract fixtures where stated in tests. XGBoost/DNN training and the complete raw-data pipelines were not executed in this environment.

Commands:

```bash
PYTHONPATH=/private/tmp/302037-maintenance-deps PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 /usr/local/bin/python3.12 -m pytest -q
PYTHONPATH=/private/tmp/302037-maintenance-deps make report audit PYTHON=/usr/local/bin/python3.12
```

The audit verifies **49 declared historical artifacts**, retained result arithmetic, local Markdown links and newly generated completion manifests. It does not validate the historical raw inputs. All withdrawn output bytes match the reviewed baseline. Figure receipts record the files used for their regeneration, not fictitious historical raw-data provenance.

The recorded cluster path `/bigdata/godziklab/shared/Xinru/302038` was absent. A depth-three search under the two checked project roots did not locate a replacement. Corrected full-cohort ML/spatial runs remain pending input restoration. The necrotic-core distance analysis was removed from the active workflow because its units could not be established; its old table and image are preserved with a withdrawal notice.

Version 0.2 requires Python >=3.11, matching Squidpy 1.8.2. `cell_features` now rejects jointly integrated/legacy QC input; `spatial_stats` now requires section metadata and no longer computes the old Ripley statistic. These intentional API changes prevent recurrence of the reviewed failures.
