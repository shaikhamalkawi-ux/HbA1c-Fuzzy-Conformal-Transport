# R06: measurement-anchored HbA1c report certification

Research draft, not clinical software. 200 fixed NHANES J source splits; six R05 models reused on new cohorts, Q5/B5 new. R05 results preserved; R05 dashboard at docs/r05.html. R06 dashboard docs/index.html embeds aggregate result tables only. No patient rows, individual predictions, or keys published. Original sources retain their own terms.

- 14,796 additional complete-panel target records across six historical US waves and selected Chile, 1,179 actual paired reports among 1,182 numeric complete cases. R05 18,978 wave records separately retained; no claim of distinct individuals or pristine holdout.
- Chile 5% actual-pair containment 39.36%; external NHANES III first-visit asymmetric 90% contract 71.59%. Q5 naive actual-report coverage 85.66%, anchored hull 92.22%, widths 2.08/2.91 HbA1c pp. No universal guarantee. Selected China Q4 coverage 73.57% (T2D 57.87%).
- Historical continuum 5% for six original models, new ensembles clean on eleven waves and exact observable hull on actual Chile reports. No full ensemble continuum on every historical case; no target tuning. Source-split spread is not a sampling CI. Historical survey design CIs conditional on fixed split-averaged fits. Selected Chile weights descriptive; release-scale assays not equivalent.
- Older R05 outcomes unchanged. Actual recorded duration only; no fasting imputation. Secondary reduced clinical and aggregate-window checks distinct from full-model coverage. No restricted data included; DiabetIA noncommercial terms remain.

## Reproduce

Set PYTHONPATH to the repository root for inherited modules. Obtain original sources from SOURCE_MANIFEST_R06.json; restore layout used by scripts: R06_work/J, R06_extra_sources/nhanes/<year>, R06_work/iii/nhanes3, R06_work/fin/finland, R06_chile_intake/extracted, R06_extra_sources/clinical_external_intake, and R06_work/mx18,mx20,mx21,usL,mx,qa. Files identified by source URLs, manifests and hashes. Inherited manifests describe the prior four targets. Original data intake codebooks and source pair-intake QA are needed for exact qualification. Use Python 3.12, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, scikit-learn 1.8.0, pyreadstat, openpyxl and matplotlib.

    export PYTHONPATH="$PWD"
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r06/experiment_r06.py --root /path/to/intake_workspace --out /path/to/results --splits 200 --workers 8
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r06/secondary_r06.py /path/to/intake_workspace /path/to/results
    python r06/legacy_targets_new_models.py /path/to/intake_workspace /path/to/results
    python r06/verify_r06_geometry.py /path/to/intake_workspace /path/to/results
    node r06/test_app_node.js docs/index.html

R06 app is aggregate evidence only; inverse region calculator is mathematical illustration. Raw sources not redistributed.
