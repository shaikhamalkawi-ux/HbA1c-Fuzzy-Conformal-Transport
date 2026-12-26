# R07 incremental gap-set and observed-miss evidence

## Completed experiment

- Frozen R06 source/model code; 100 deterministic source refits (20261001–20261100).
- Real Chile ENS selected paired-outcome panel (1,179 people), 3 fitted-model families, 7 distinct regimes. Data came from restored private original survey archives; no person-level data exported.
- 2,475,900 case-model-scenario evaluations, not independent participants.
- Exact finite union and hull had identical coverage and length in every case; disconnected-set frequency and observed gap-hit frequency were both zero. This is a negative empirical result establishing that the simpler interval is sufficient *in this finite experiment*, not a theorem that all trained ensembles or future datasets have connected sets.
- The independent T5 leaf/cell geometric oracle agreed in all 825,300 cases. All 1,413,300 feasible-reference inclusion checks, 24,759 legacy-hull first-seed comparisons, 353,700 zero-stress equality checks and 2,475,900 gap-length identities passed. The deterministic synthetic suite independently tested disconnected sets, boundary coincidences, 1,000 random unions, and 30,000 membership comparisons.

## Primary figures (unweighted; source-split means)

The single-visit asymmetrical anchor was derived from historical NHANES III first-visit paired plasma/serum reports; repeat-visit anchor includes biological fluctuations. Both are contracts, not universal error bounds.

| Regime, model | Observed union/hull coverage (%) | Width (HbA1c percentage points) | Actual miss percentage points retained from reference miss | Actual miss percentage points where reference covered but pair escaped |
|---|---:|---:|---:|---:|
| III same90 asym, B5 | 90.251 | 2.747 | 8.848 | 0.901 |
| III same90 asym, Q5 | 92.195 | 2.899 | 7.093 | 0.713 |
| III same90 asym, T5 | 91.819 | 2.855 | 7.397 | 0.784 |
| III repeat95 asym, B5 | 92.160 | 3.043 | 7.374 | 0.466 |
| III repeat95 asym, Q5 | 93.377 | 3.257 | 6.096 | 0.528 |
| III repeat95 asym, T5 | 93.264 | 3.196 | 6.220 | 0.516 |

Reported miss categories partition actual misses by observed events and are not causal attribution. Mean naive alternative coverage: B5 83.775%, Q5 85.597%, T5 83.556%. The same90 asymmetric contract covers only 71.586% of actual Chile pairs; repeat95 asymmetric covers 89.907%. The Chile outcome sample was previously exposed in R06 and selected by clinical criteria: this is new analysis, not a pristine prospective validation or representative population inference. Weighted companion is a selected-sample description only.

## Reproduce

Retain all inherited R06 code files. Set PYTHONPATH to the directory holding R06's experiment_r06.py, audit_r05.py, certified_bands_r05.py, and dependencies. Set DATA_ROOT to authorized original sources laid out as in R06 (see R06 data acquisition manifests). Tested Python 3.12, pandas 2.2.3, numpy 2.3.5, sklearn 1.8.0, pyreadstat 1.3.9. Use locked requirements in the parent package where possible.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=/path/to/r06/code python union_r07.py --root "$DATA_ROOT" --out results --splits 100 --workers 4
    PYTHONPATH=/path/to/r06/code python test_union_r07.py

Outputs:
- union_r07_aggregate.csv: full model/scenario/age/weighting aggregate table.
- union_r07_split_metrics.csv: per-source split aggregate outcomes (no individual records).
- union_r07_split_dispersion.csv: 2.5/50/97.5 percentiles across refits; these are not population CIs.
- union_r07_QA.json: counts, raw archive hashes, and test assertions.
- synthetic_union_QA.json: separate non-empirical exact geometry testing.

Use the inherited data acquisition instructions and licenses; do not redistribute raw source/survey participant data.
