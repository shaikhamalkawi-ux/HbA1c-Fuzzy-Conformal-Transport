# Exact Prediction Sets and Decision-Stability Radii under Measurement Disagreement
131p3 H1 HbA1c — R11 (27 December 2026), author-free scientific review release.
 
## R11 scientific additions
* Directional certificate for finite affine lower and upper endpoints with independent slopes, asymmetric relative report support and endpoint attainment. Theorem 4 specializes to R10's constant-cell threshold.
* Independent exact-rational verification (3,001 maps; 60,470 assertions, 7,039 exact-event comparisons). The clinical rerun uses the source's 2,219 development records, 1,912 actual-pair outcomes and frozen 40 splits; 4,588,800 exact category masks and 4,588,030 away-from-boundary certificate assertions agree; 770 near-event comparisons excluded only from the latter.
* Direct multinomial logistic and classification-tree confidence and conformal alternatives, plus source-yield-matched comparisons. 7,680 aggregate split rows. No new participants or raw outcomes; no target-selected operating settings. The earlier numerical, clinical and sensor evidence remains archived (45,877 external outcome records, not unique people; separate sensor audit 613 common hours with 122 test hours).
* New directional stability, risk–yield, cohort flow and device transfer figures. Application adds interactive direction and aggregate comparison tabs; local script test covers 164 checks.
 
## Replay
Restore the source files using earlier release manifests; the exact same person-disjoint private anchor/outcome files and source input directory are required. Use PYTHONPATH=code, OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1 and the supplied locked requirements. Keep participant-level derived files private.
 
```sh
python code/test_directional_r11.py results/r11_math_QA.json
python code/run_directional_r11.py /path/to/inputs results
python code/build_r11_evidence.py results latex
python code/build_r11_app.py results app
node code/test_app_r11_dom.js app/r11.html
```
R11 uses the existing R10 code, application template/data and results from the archive. No participant records in public repository. Scientific paper and supplement in Drive, not in public GitHub. The public app presents aggregate research evidence only and is not clinical decision support. Code and aggregate evidence are published as authorized; earlier releases remain intact.
