# R07 — Measurement-anchored robust prediction under cross-population shift

**Latest (26 December 2026):** [R07 research release and reproducibility](r07/README.md) · [R07 aggregate research dashboard](https://shaikhamalkawi-ux.github.io/HbA1c-Fuzzy-Conformal-Transport/r07.html) · [R06 archive](https://shaikhamalkawi-ux.github.io/HbA1c-Fuzzy-Conformal-Transport/r06.html).

New external evidence: 739 NHANES III second-examination full-panel outcomes and four new reduced-input cohorts (10,760 eligible records). Exact feasible union, source-only risk-budget allocation, real paired report evaluation, and negative findings. Prior outcomes and code retained. Research aggregates only: no person-level records, clinical diagnosis or population guarantee.

---

# R06 — Measurement-anchored HbA1c report certification

**R06 (26 December 2026):** [R06 research and reproducibility notes](r06/README.md) · [R06 archived evidence explorer](https://shaikhamalkawi-ux.github.io/HbA1c-Fuzzy-Conformal-Transport/r06.html) · [R05 archived explorer](https://shaikhamalkawi-ux.github.io/HbA1c-Fuzzy-Conformal-Transport/r05.html).

R06 adds genuine paired glucose measurements, six historical US waves and a selected Chile cohort, two source-trained nonlinear ensembles, and reduced-panel secondary transport checks. Across 11 complete-panel target waves there are 33,774 wave records (not unique individuals). The Chile paired analysis has 1,179 observations. Coverage, interval width, calibration limitations and negative findings are reported together. Research-only; not a clinical tool.

---

# R05 — Exact continuous-report certification for HbA1c

**R05 (25 December 2026):** four official target waves, 18,978 target records, 6 frozen predictors, 200 source splits. [R05 dashboard](https://shaikhamalkawi-ux.github.io/HbA1c-Fuzzy-Conformal-Transport/r05.html) · [R05 protocol](R05_PROTOCOL.md) · [source provenance](source_provenance_r05.md). Prior release history follows.

At 5% hypothetical report stress, unweighted exact hull coverage (A5 / S5 / Tree CQR): MX 2018–19 84.46 / 82.22 / 85.80%; MX 2020 85.26 / 88.44 / 90.75%; MX 2021 83.76 / 88.18 / 89.91%; US 2021–23 91.20 / 90.59 / 91.96%. S5 did not universally improve coverage. US conditional design-based S5−A5 coverage difference: −0.53 pp (95% CI −1.35, +0.30); age 65+ −1.50 pp (−2.55, −0.44). Tree CQR has greater observed coverage and min wave×age than the comparators, but not universally better interval score or MAE. The 200 source splits overlap; these are not independent statistical trials. All hull intersections nonempty by construction. The data and dashboard are aggregate research only; no clinical decisions.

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

## R04 — official second ENSANUT wave and nonlinear exact certification (25 December 2026)

**Latest research version.** The R03 one-wave full-model results and application remain accessible at docs/r03.html, and R01/R02 at docs/r02.html. The official INSP ENSANUT 2021 [source portal](https://ensanut.insp.mx/encuestas/ensanutcontinua2021/descargas.php) and [methodology](https://doi.org/10.21149/13348) provide the blood and anthropometry CSV archives, catalogs, questionnaires (six original files, verified SHA-256). The 2022/2023 glucose files were screened but lack the full required HbA1c and TG panel; no fabricated complete validation wave is claimed.

- Exact one-to-one FOLIO_I / FOLIO_INT: integrated blood 11,640 rows, adult complete positive panels 2,381, exact body matches 2,342, all age/sex consistent; final 2,139 (830/990/319). Correct age-routing: below 60 an01/an04, 60+ an12/an15 standing, an11=4; no sitting/knee-height replacement. 469 age 60+ eligible. Standing measurement status and positive venous chronic-disease weight; conservative common discrepancy gate 0.4 kg and 1 cm, documented 2021 height wording >1 cm. Exclude coded pregnancy/unknown; blanks are not proof. Median fasting 11 h (8–18), BMI 28.779. Earlier ENSANUT 2020 n=2,120 unchanged.
- Source-frozen NHANES 2017–18 n=2,219 and same 200 split indices. Four matched model specifications: affine 4, affine 5 (+fasting), log-transformed 5 (glucose, TG), monotone spline 5 (glucose knots 100,126,180, nonnegative segment slopes; free age/BMI hinges and log TG; profiled NNLS). No target-label tuning.
- New monotone nonlinear exact finite event theorem: clipped moving supports, continuous monotone glucose function and half-open partitions imply common-direction endpoint monotonicity on regimes; exact event values and one-sided limits suffice even at spline slope changes. New joint separable monotone support invariance proof extends affine identity; explicit nonmonotone counterexample h(z)=(z−1)^2 at z=1 and e=.1 gives intersection [0,.01] instead of {0}. Joint experiment uses log model's monotone BMI and TG terms, not unjustified spline-hinge joint equality. Nominal log model displacement may contract asymmetrically.
- At hypothetical ±5% glucose stress, **2021** affine-fasting nominal → hull 75.69% → 83.76%; log 65.10% → 78.92%; spline 85.31% → 88.18%. Spline vs affine-fasting hull: +4.43 pp overall (200/200 paired splits positive), width 1.817 → 1.663, score 3.339 → 3.008, point MAE 0.469 → 0.413. **2020** spline 88.44% vs affine-fasting 85.26%, +3.18 pp (195/200 positive). Log performs worse on both waves; retained. Worst wave × age spline 78.78%, affine-fasting 74.08%, log 70.01%; minimum per split then averaged.
- Joint ±5% glucose, ±2% BMI, ±5% TG: log hull retains 75.67% (2020) / 78.92% (2021), additional mean width .0058/.0059 pp; 2021 nominal 65.10% → 64.88%. Source-glucose-support sensitivity excludes only measured reference glucose outside complete source range 47–451 mg/dL (2/4 records); primary retains all, including 869 mg/dL 2021. Weighted summaries descriptive, no survey-design confidence intervals.
- 200 splits, 259,200 interval metric rows, 12,800 point metric rows and 800 joint rows. **112,437,600 scalar endpoint inclusion and joint cancellation checks**; all spline glucose slopes nonnegative. Four additional independent regression tests: earlier affine event oracle, 2,001-point nonlinear report grids with sign/threshold/extreme cases, monotone joint transform identity, and nonmonotonicity counterexample. R03 320 affine aggregate configurations reproduce all coverage metrics exactly; only 16 width/score configs at 10% partition hull differ by at most 2.429e−6, consistent with boundary rounding treatment. No 5% result changed. Source and target data may involve serum/plasma, integer-hour, protocol, selection differences. Two survey waves are distinct official releases, not proven disjoint participants; no nominal clinical guarantee.

### Reproduction R04

    python -m pip install -r requirements.txt
    python download_data.py --cache cache_nhanes --manifest downloaded_source_manifest.json
    python download_ensanut.py --cache cache_ensanut2020
    python download_ensanut2021.py --cache cache_ensanut2021
    python -m unittest discover -s . -p 'test_*.py'
    OPENBLAS_NUM_THREADS=1 python nonlinear_audit.py --nhanes-cache cache_nhanes --ensanut2020 cache_ensanut2020 --ensanut2021 cache_ensanut2021 --out results_r04 --splits 200
    node test_dashboard_r04.js
    python -m http.server 8000 --directory docs

The R04 application exposes 2 waves × 4 models × 4 stress levels × 2 weighting choices, paired matched comparison, age coverage, worst-wave endpoint and CSV export. Source manifests and aggregate tables are public; no participant microdata, participant identifiers or individual predictions are redistributed. The official-file archive is stored separately by the project. Code CC0; source data retain their own terms. Not for clinical prediction or diagnosis.

## R05 — four-wave tree/GAM continuous-report and survey-design audit (25 December 2026)

**Current release: R05.** Previous R01–R04 are retained; R04 dashboard is `docs/r04.html`. New paper: *Exact Continuous-Report Certification for Nonlinear and Tree-Conformal HbA1c Models: A Four-Wave Transport Audit*. This is a research draft, not a peer-reviewed new paper or clinical application.

R05 prospectively fixes an analysis contract **within this retrospective run** (`R05_PROTOCOL.md`) before computing the new target metrics. Adds official ENSANUT 2018–19 (11,911 adult records, exact four-field key, age/sex agreement) and full-food-fast NHANES 2021–23 (2,808 adult records, CDC TG backward bridge). The US L cycle was previously examined in the foundation and early project versions: temporal re-test, not untouched external validation. All six models use the original 200 age-stratified NHANES 2017–18 splits (2,219 source); same eligible target records across each model. R04 Mexican cohorts remain 2,120 and 2,139. Official source hashes in the three existing source manifests and the two new manifests. Clinical input use is deliberately absent.

Four R04 predictors plus **GAM** (unconstrained penalized piecewise-linear additive predictor, fixed slopes/hinges, ridge .5) and **tree-CQR** (depth-5 squared-error tree, at least 40 training cases per leaf, fit-set empirical .05/.95 quantiles, median point, source calibration CQR correction per glucose bin). New finite exact certificate enumerates nonempty leaf×calibration cells, report events, exact threshold values and one-sided regimes; piecewise-affine GAM additionally checks lower/upper candidate-line crossings. Nominal intersection can be empty; propagated hull includes clean reference interval under the stipulated support contract. Not a clinical guarantee, not a claim actual laboratory errors equal ±2/5/10%. The exact computation uses real-arithmetic event derivation implemented in floating point, verified with independent rational oracle and numerical tests; not arbitrary-precision interval arithmetic.

For NHANES L we use official WTSAF2YR, SDMVSTRA, SDMVPSU, full positive fasting-weight PSU frame and ratio Taylor variance of **split-averaged target response**, including paired S5 vs A5. Zero XPORT weights represented by tiny positive parser artifacts are normalized to exactly 0; CDC codebook confirms 635 zero weights. Mexico weights descriptive only. Stress, wave, group, weighting and model selectors use aggregate data. No raw health records or individual predictions published.

Reproduce (Python 3.12, pinned dependencies):

    python -m pip install -r requirements-r05-lock.txt
    python download_r05.py --root cache_r05
    python -m unittest discover -p 'test_*.py'
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python audit_r05.py --nhanesJ cache_r05/nhanesJ --nhanesL cache_r05/nhanesL --ensanut2018 cache_r05/ensanut2018 --ensanut2020 cache_r05/ensanut2020 --ensanut2021 cache_r05/ensanut2021 --out results_r05 --splits 200 --workers 1
    python -m http.server 8000 --directory docs

Public origin: [CDC NHANES 2021–23 laboratory components](https://wwwn.cdc.gov/nchs/nhanes/Search/DataPage.aspx?Component=Laboratory&Cycle=2021-2023), [INSP ENSANUT 2018–19](https://ensanut.insp.mx/encuestas/ensanut2018/descargas.php), [CDC TG bridge](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/TRIGLY_L.htm), [variance guidance](https://wwwn.cdc.gov/nchs/nhanes/tutorials/varianceestimation.aspx). Original code CC0; data retain source terms and are not redistributed in this repository.
