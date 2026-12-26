# R07 — Measurement-anchored robust prediction under cross-population shift

Project **131p3 H1 HbA1c**, 26 December 2026. Anonymous journal-style research draft; not clinical software. No raw participant data or model-level personal predictions in public GitHub.

## Scope and results
- R06 is immutable: 33,774 complete-panel target wave records in 11 waves, 2,219 source records. R07 adds a 739-record second-exam NHANES III full outcome cohort (733 actual paired subset) and four new independent reduced cohorts, Bangladesh 268, India 167, Japan 147, Dalian (China) 10,178. 34,513 previous/new full-panel records plus 10,760 newly eligible reduced records = 45,273 heterogeneous target records, not unique people or one pooled model denominator.
- 8,070 nonrepeat first-exam anchors: all repeat participant IDs excluded; 40/40/20 development/calibration/holdout. Earlier R06 broad anchor did include some repeat people; this is a new outcome endpoint, not entirely untouched individuals.
- Actual Chile exact union 2,475,900 case/model/scenario evaluations, 100 fixed seeds. Zero gaps in tested fitted sets. 825,300 independent exact T5 oracle and 1,413,300 reference-inclusion verifications; finite model geometry, not a clinical guarantee.
- Source-only risk budget selected from four candidates; refit 60/20/20 source split, separately calibrated report radius. 1,529,600 paired checks. Source-width-matched uniform comparator: target width is not fixed. A5 selected hull in NHANES III 97.60% coverage (width 2.754), uniform 99.24% (width 3.170). In Chile 94.25% vs 93.67%, with greater hull width, essentially equal interval score. No guarantee under shift; the 10% nominal risk bound is not established empirically.
- Independent new clean full-panel outcome benchmark: all eight methods below nominal 90% on NHANES III. Dalian reduced-panel A4/Q4/B4 coverage 86.72/94.31/94.54%; diagnosed phenotypes undercovered; selected Bangladesh 70.69/81.43/81.35%; India 98.51/96.87/96.85% (highly outcome-conditioned); Japan 78.48/83.76/89.14%. No universal superiority.
- Models and input sets are distinct; no fasting duration imputation, no post-load report substitution. Historical scales as released; selected cohorts not population samples. Split ranges describe algorithm stability, and conditional target bootstrap is not survey design inference.
- New results: 9,600 risk + 10,400 NHANES III clean + 19,200 independent reduced split-level rows plus union rows. Exact counts/logs are in QA; not independent patients or trials.
- Live aggregate dashboard: https://shaikhamalkawi-ux.github.io/HbA1c-Fuzzy-Conformal-Transport/r07.html . Earlier dashboard archives r06.html and r05.html.

## Reproduce
Read protocol and source manifest, source-specific QA and README files. R06 code/inputs retain original layout. Restore from official raw sources (R06 input data lineage is documented in previous release). Use Python 3.12 with requirements-r06-lock.txt; extra input parsers xlrd, libarchive-c, pyreadstat, openpyxl. Set PYTHONPATH to code/ plus the inherited repository root/r06, with OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1.

1. Obtain original CDC NHANES III archive, R06 source J and Chile files from the previous source intake. Use prepare_nhanes3_outcomes.py to produce private derived tables and intake QA. Never publish these tables.
2. Run nhanes3_clean_benchmark.py, union_r07.py (and test_union_r07.py), risk_budget_r07.py with the restored root/paired input paths; scripts provide command-line arguments and exact default seeds. See the source-specific readmes and original per-stage QA.
3. Acquire independently deposited reduced data using get_r07_external_sources.py and external_source_manifest.json. Run bangladesh_r07.py and india_r07.py with 200 seeds, japan_r07.py and dalian_r07.py with 100. Raw sources retain CC BY terms; original data are linked, not republished in GitHub.
4. Run build_r07_tables.py and build_supp_r07.py from the complete private Drive bundle after restoring results/ and latex/. Render main.tex and supplement.tex (Tectonic or standard LaTeX/BibTeX). The app template is combined with data_r07.json into one standalone r07.html.
5. Run test_app_r07_node.js for data/interaction smoke tests and test_app_r07.js for real desktop/mobile browser tests if Chromium available.

Original code by this research project is released under CC0 where applicable. Third-party dependencies, original deposits and inherited material retain their own licenses. Investigator review of authorship, ethics, declarations and target journal format remains required.
