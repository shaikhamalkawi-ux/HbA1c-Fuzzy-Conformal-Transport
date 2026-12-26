# 131p3 H1 HbA1c — R10 | 27 December 2026
**Decision Stability under Measurement Disagreement: Exact Prediction Sets and Independent HbA1c and Sensor Audits**

This release preserves R09 unchanged in baseline_R09 and carries forward all prior aggregate evidence, figures, source and methods. R10 adds exact ordinal decision image, singleton equivalence and first-loss critical radius, and unconditional wrong-singleton risk certificate; restricted empirical two-interval residual comparison; 40-seed re-trained actual-pair decision audit; independent DiabHealth and EPA environmental data. These are research audits, not clinical or regulatory decision support. No target outcomes are used for training or selection. DiabHealth has two overlapping analytic scopes (604 and 545); the latter is not additional. EPA comprises 613 matched hours, of which 122 are held out, not subjects. No clinical participant rows are shared.

## Reproduce
Restore the original CDC/Chile source inputs using R09 source manifests and prepare_nhanes3_outcomes.py. See supplement for paths. Download independent data: python code/download_independent_r10.py /path/to/inputs/independent source_provenance/r10_independent_manifest.json. EPA public files are also included in this consolidated package. The DiabHealth dataset is fetched directly from the cited repository rather than re-distributed.

Install the pinned requirements in code/requirements-r06-lock.txt plus narwhals==2.31.0. Set OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1. From package root:
- python code/test_decision_r10.py results
- python code/run_decision_r10.py /path/to/inputs results
- python code/diabhealth_r10.py /path/to/inputs results
- python code/epa_r10.py /path/to/inputs/independent results
- python code/build_r10_evidence.py results latex
- python code/build_r10_app.py results app
- node code/test_app_r10_dom.js app/r10.html

Manuscript and supplement PDF are together in paper/. Editable LaTeX includes all source figures and tables. The dashboard uses only aggregate evidence. R09's 500 multilayer resamples are retained, not newly rerun.

Public repository: restore R09 dashboard template/data from ../r09/app and earlier inputs separately; split aggregates and manuscript package are available in the versioned research archive. No raw clinical data or participant records included.
