# Partition-aware fuzzy envelopes for conformal HbA1c prediction

Research software and aggregate NHANES reliability results, R01 (2026-12-25). This is an inspectable extension of the published Bioengineering study, not a clinical prediction service or a peer-reviewed result from the new conference paper.

**Research basis:** Alwedyan et al. (2026), *Subgroup Calibration of HbA1c Predictions Across NHANES Cycles: Partition Choice and Temporal Transport*, [DOI: 10.3390/bioengineering13111373](https://doi.org/10.3390/bioengineering13111373). Original [public repository](https://github.com/shaikhamalkawi-ux/HbA1c-Age-Aware-Reliability-NHANES).

## Reproduce

From a Python 3.10+ environment:

    python -m pip install -r requirements.txt
    python -m unittest discover -s . -p 'test_*.py'
    python audit.py --cache cache --out results --splits 200
    python cut_sensitivity.py --cache cache --out results --splits 200
    python -m http.server 8000 --directory docs

Download files directly from official CDC NHANES URLs; compare the source hashes in the generated source manifest with source_manifest.json. Open http://localhost:8000 for the local research dashboard. The published dashboard consumes aggregate tables only. The pipeline does not export participant-level predictions or analytic tables.

## Analysis contract

- Development: 2017–2018, ages >=20, complete age/BMI/glucose/TG/HbA1c, positive fasting weight, fasting duration 8 to <24 hours. 2,219 adults; 666/991/562 in age groups 20–39/40–64/65+. 200 stratified 80/20 source fitting/calibration splits using seeds 20261001–20261200. Models and calibration quantiles are frozen before target evaluation.
- Targets: 2013–2014 (2,523), 2015–2016 (2,235), 2021–2023 (3,044); separate same-program samples with positive fasting weight and complete covariates. Later-cycle released TG is renamed and mapped to earlier scale using CDC's documented backward equation, as in the foundation study (the codebook scale is mg/dL; the bridge prose has a unit-label inconsistency). No independent clinical cohort.
- Reference model: affine pooled OLS on age, BMI, fasting glucose, and triglycerides. Residual order statistics at nominal 90% coverage. Glucose partitions [0,100), [100,126), [126,infinity) mg/dL (inherited analytic boundaries, not diagnoses); age groups are reporting groups.
- Stress test: hypothetical reported glucose = observed reference glucose × (1+d e), with d in {-1,0,+1}, e in {0,.02,.05,.10}. Other measured covariates and HbA1c are held fixed. These are prescribed scenario bounds, not measured assay errors.
- Five comparators: global residual calibration, glucose Mondrian, global propagated interval, center-bin propagated interval, and exact partition-aware hull. The full hull includes each intersected bin's limiting interval endpoints. Membership levels from 0 (full support) to 1 (center) are evaluated at 5% stress.
- Aggregate outcomes: per-direction coverage, worst direction, simultaneous coverage across all three scenarios (per participant), mean interval width and interval score across the scenarios. Age-group minimum and spread are computed per split. Fasting-weighted values are descriptive; no design-based population inference or temporal coverage theorem is asserted.

## Results files

- docs/aggregate.csv: 200-split mean summaries by cycle, stress magnitude, method, age group and weighting.
- docs/subgroup.csv: within-split age-minimum and spread with empirical split percentiles (not confidence intervals).
- docs/alpha_cut.csv: membership sensitivity plus full clean-reference-band containment and center-bin failure rates.
- docs/cohorts.csv: cohort reconstruction counts.
- source_manifest.json: 21 source data files with cryptographic hashes.
- references.bib: verified research references, including the foundation article, related fuzzy uncertainty and audit studies, and the dataset.

## Interpretation and reuse

The support hull contains the reference glucose-Mondrian interval if the assumed bound holds and other covariates are unchanged; this is a deterministic set-inclusion result, not proof of clinically valid predictions or a coverage guarantee under temporal drift. The original measured NHANES glucose is the reference for hypothetical perturbations, not known error-free latent glucose. Expanded width and score trade-offs must be reported with coverage. Do not use the dashboard to diagnose, treat, or substitute for laboratory testing.

Original project code is released under CC0-1.0. CDC public-use data retain their source terms; no individual records are redistributed. References and the published foundation article retain their respective copyrights. Please cite the foundation DOI when reusing its context and cite this repository's specific commit for the new software.

## R02 — independent cross-survey and continuous-stress audit (25 December 2026)

The R01 files and four-feature temporal analysis are unchanged. R02 adds a **common-feature model** (age, glucose, triglycerides; no BMI) fitted/calibrated on the identical 200 NHANES 2017–2018 source splits. No target outcomes are used for fitting, calibration, or selecting perturbation magnitudes. A common predictor specification is used for three NHANES target cycles and independent Mexico ENSANUT 2020.

- Source: [Pineda Rico (2026) processed ENSANUT data, version 3](https://doi.org/10.5281/zenodo.22864832), CC BY 4.0; official program [INSP ENSANUT](https://ensanut.insp.mx/); survey measurement descriptions [Basto-Abreu et al. (2021)](https://doi.org/10.21149/12842). The downloaded bytes are pinned to an exact upstream commit and checked against Git blob SHA-1 and SHA-256.
- 2,332 complete positive adult records of 2,373 in the 2020 biomarker CSV; 915/1044/373 age group counts. Decimal commas are normalized; 45 ages above 80 are capped at 80 to match NHANES. No row-order BMI linkage, no BMI imputation, no survey weights or individual fasting-duration/pregnancy exclusions available. This is a processed extract, not a replication of the official study's cohort.
- Candidate 2023 extract rejected because its age field is limited to 1 and 2, incompatible with adult years. We publish only source manifests and aggregate results, not participant records. Upstream data are CC BY 4.0; original code remains CC0.
- New exact finite event reduction computes intersection across **every** possible reported glucose value in the bounded stress domain, rather than sampling three scenarios. It evaluates threshold-crossing events and one-sided limits. The robust hull protects every outcome already in the clean reference band under the stipulated error bound; this is not a coverage theorem for cross-survey deployment.
- At ±5% Mexico, nominal Mondrian continuum coverage 76.84%, hull 85.50%; minimum age-group continuum coverage 71.04% / 80.90%; mean widths 1.515 / 1.811 HbA1c percentage points. Global envelope overall 87.70%, minimum age coverage 78.18%, width 1.848 and score 3.602, vs hull score 2.933. Report negative and efficiency trade-offs, not just improvements.
- 64,000 split-method-group-stress summaries, 32,428,800 directly executed containment checks across three scenarios and continuum intersections, 600 independent rational-oracle cases across five methods (6,000 endpoint comparisons). Test both positive, negative and zero slopes. Aggregate outputs in docs/common_aggregate.csv, docs/common_subgroup.csv, source provenance in external_manifest.json. R01 app view is retained as a model-specification option.

To reproduce R02, after installing requirements:

    python -m unittest discover -s . -p 'test_*.py'
    python external_audit.py --nhanes-cache cache --external-cache cache --out results_r02 --splits 200
    python -m http.server 8000 --directory docs

Only aggregate sample summaries are reported. No clinical use, diagnostic thresholds, population inference, or nominal cross-survey coverage guarantee.

## R03 — official ENSANUT linkage and joint measurement-stress audit (25 December 2026)

R03 is the latest version; the earlier R01/R02 results and dashboard remain accessible at `docs/r02.html`. The Mexican target is **official INSP 2020**, not an additional independent Mexican cohort relative to R02. See the [official portal](https://ensanut.insp.mx/encuestas/ensanutcontinua2020/descargas.php) and method paper [Basto-Abreu et al.](https://doi.org/10.21149/12842).

- All eight downloaded source CSV ZIPs, catalogs and questionnaires have a verified SHA-256 in `official_manifest.json`; the portal's actual form fields are retained for reproducibility. No participant data in this repository.
- Exact blood/anthropometry composite key: FOLIO_I, FOLIO_INT, ID_INT; 2,235/2,373 blood records match one-to-one, all agree on age and sex. 138 unmatched; no imputation. The separately inspected adult vaccination/tobacco file overlaps only one exact participant key and does not enter the model. Primary target 2,120 (838/955/327 by age); relaxed replicate sensitivity 2,138. Documented fasting san04: 8–18 h, median 11. BMI from replicate means in kg and cm/m; excludes published missing measurement codes and discrepancies >=0.4 kg or >=1 cm (third readings not released). Reported pregnancy or unknown physiology excluded; blank is not proof of nonpregnancy. No additional BMI trimming.
- Identical source fitting/calibration splits (NHANES 2017–18, n=2,219), identical Mexican rows; compare common (age, glucose, TG), full (+BMI), and extended (+fasting hours). All source parameters frozen; no target-label fit.
- At hypothetical ±5% glucose stress, full nominal Mondrian vs partition hull: continuum coverage **76.57% → 85.24%**; min age coverage **70.52% → 79.81%**; width 1.496 → 1.788; interval score 3.066 → 2.932. Full global envelope overall 87.53%, min age 78.36%, width 1.821 and score 3.596. The common hull (85.66%) marginally outperforms the full (85.24%) and extended (85.26%) hulls on these matched rows. BMI addition does not improve mean point MAE (paired +0.0015 pp); fasting hours further changes MAE +0.0003 pp. Negative findings retained.
- New rectangular-support theorem: for independent reciprocal forward measurement-error supports in BMI and TG, separable affine extrema yield a joint hull; the exact intersection over all admissible joint reports equals the glucose-only intersection, while report-wise width grows. At ±5% glucose, ±2% BMI, ±5% TG, full joint hull coverage stays 85.24%, extra width 0.0096 pp. Unpropagated Mondrian contracts to 76.12%. This identity is deterministic and does not guarantee clinical validity or coverage under shift.
- Replicate-relaxed full hull 85.25% vs primary 85.24%; descriptive blood-weighted primary 86.10%; no population inference. Serum vs plasma and rounded fasting hours remain comparability limitations.
- 200 splits, 104,000 split summaries, 3,200 joint split summaries, 25,454,400 executed scalar inclusion/cancellation checks; independent corner-oracle, nominal-shrink, sign and boundary tests. Results and app expose aggregate records only, not personal health information. No clinical use.

Reproduction (Python 3.10+):

    python -m pip install -r requirements.txt
    python download_data.py --cache cache_nhanes --manifest cache_nhanes_manifest.json
    python download_ensanut.py --cache cache_ensanut
    python -m unittest discover -s . -p 'test_*.py'
    python official_audit.py --nhanes-cache cache_nhanes --ensanut-cache cache_ensanut --out results_r03 --splits 200
    node test_dashboard_r03.js
    python -m http.server 8000 --directory docs

The manifest is byte-pinned and fail-closed; original dataset source terms remain applicable. Original software CC0. Public app: https://shaikhamalkawi-ux.github.io/HbA1c-Fuzzy-Conformal-Transport/
