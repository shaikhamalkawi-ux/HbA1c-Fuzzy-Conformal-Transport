# R07 incremental NHANES III validation endpoint

## Provenance and separation

NHANES III (1988–1994) first laboratory and repeated examination laboratory/examination public-use releases, NCHS/CDC, https://wwwn.cdc.gov/nchs/nhanes/nhanes3/default.aspx. The CDC data and SAS layouts already resided in the R06 project intake ZIP, SHA256 f68a97f020943cec08e58ca45889b9faecb4f498fbf54b881611966286916fd9. This is a new outcome endpoint derived from the existing official source archive, **not a new country, newly collected data, nor a pristine previously unseen raw cohort**. R06 used first/repeat glucose measurements as disagreement anchors; it did not test second-examination HbA1c prediction outcomes. File-level hashes, exact one-based inclusive field offsets, eligibility and anchor overlap checks are in `nhanes3_intake_QA.json`. Parse measured reported values without imputing fasting or other features. No release-scale assay equivalence is asserted.

* Source NHANES 2017–2018, 2,219 adults, training/calibration partitions unchanged. R07 clean benchmark uses fixed first 100 seed IDs of R06's 200, no hyperparameter search.
* Second exam links 2,596 unique participants to first exam via SEQN; 2,160 aged at least 20 years. Complete positive HbA1c GHR, reference plasma glucose G1R, reference serum TG TGR, BMI BMRBMI, recorded fasting [8,24) hours and documented HbA1c assay yield 739 adults. Age at first interview top-coded at 80 to match source convention. Outcome panel is selected, unweighted.
* 733 have second-exam biochemical serum glucose SGR as an observed alternative. Independent 90% contract uses first-exam SGP/G1P-1 from 8,070 people excluding **all** 2,596 second-exam people; zero overlap; 90%-asymmetric radii 0.115566 and 0.090909. Observed second-exam containment 91.814% versus 62.074% under ±5%.
* Cross-visit sensitivity uses previous visit first-exam reference plasma G1P as alternative to second-exam G1R for the same second-exam HbA1c and covariates. First and second fasting >=8 and <24h, 1–52 days apart. Deterministic SHA256 split of IDs creates 388 report-pair calibration participants; 324 disjoint heldout complete outcome participants. 679 complete repeat-eligible outcomes before split, not additive to 739; the 388 anchor sample does not require complete second-exam outcomes. 90%-asymmetric radii 0.115900 and 0.148199; holdout observed containment 88.889% vs 52.160% under fixed ±5%. Median elapsed 16d. Includes temporal/biological differences, not pure instrument error.
* 733 and 324 are overlapping subsets of 739; do not sum them as independent cases. Anchor report-pair panels are not outcome validation counts. Do not claim new-country replication or current-clinical applicability.
* CDC second-lab codebook GHR note describes DiaMat ion-exchange HPLC and alternate affinity chromatography standardized to DCCT; alternate methods chosen for abnormal chromatograms/variants or degradation. Assay strata in clean benchmark are descriptive, not causal assay differences nor formal harmonization.

## Replay

Place original extracted source J files in `<root>/R06_work/J` and extracted NHANES III intake ZIP in `<root>/R06_work/iii` (contains `nhanes3/`). Use inherited R06 locked dependencies and code. Run:

    python prepare_nhanes3_outcomes.py <root>
    export PYTHONPATH=/path/to/R06/code
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python nhanes3_clean_benchmark.py --root <root> --out <results> --splits 100 --workers 2

Parser writes participant-level derived scratch tables into `<root>/r07_private`. These are internal only and must not be included in public repositories, app or package. Only this code, aggregate QA and aggregate/split metrics are public research outputs. Bootstrap resamples target participants conditionally on 100 frozen fits, as descriptive IID sensitivity in a selected panel, not valid population CIs or estimates accounting for survey design. Repeated source-split dispersion is not a sampling SE. A negative result (all eight clean models under nominal 90%) is preserved.
