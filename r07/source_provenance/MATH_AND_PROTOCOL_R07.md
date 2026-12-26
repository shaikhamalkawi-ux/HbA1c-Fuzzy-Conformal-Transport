# R07 mathematical and analytical extension — scope lock

The R06 inverse-report feasibility, exact interval hull, and probability union-bound are inherited (not claimed novel). The new method is an exact *gap-preserving report set* and an observed-failure decomposition. This R07 experiment uses previously exposed cohort labels and frozen R06 model definitions and anchor quantiles. It is not an untouched replication, nor is the new method guaranteed to yield narrower sets.

## 1. Set envelope and geometry

For a positive alternative report $v$ and anchor $(a,b)$ with $0\le a<1$, $b\ge0$, define $S(v)=[v/(1+b),v/(1-a)]$ and fix other covariates $z$; the base calibrated interval $C(g,z)=[L(g,z),R(g,z)]$ is nonempty. Let
$$
U(v,z)=\bigcup_{g\in S(v)} C(g,z),\qquad H(v,z)=[\inf_{g\in S(v)}L(g,z),\sup_{g\in S(v)}R(g,z)].
$$
The set $U$ is the inclusion-minimal prediction set containing every feasible base interval: any set $D$ containing all those intervals must contain their union. The interval $H$ is the minimal closed interval containing the union; hence $U\subseteq H$. On the event $B=\{-a\le v/g-1\le b\}$, $g\in S(v)$, so $C(g,z)\subseteq U(v,z)\subseteq H(v,z)$. This is a deterministic statement about feasibility, not a claim that $g$ is latent or true glucose. It does not require a bound on model error.

For finite axis-aligned tree ensembles, fix $z$. Collect every positive glucose split and calibration boundary. The partition comprises open intervals between successive boundaries and the boundary singletons. The base interval is constant on each cell; the explicit singleton avoids ambiguous ties if tree and calibration splits coincide. For each cell intersecting $S(v)$, obtain one base interval from its representative. Sorting the resulting $k$ intervals by their lower endpoints and merging when adjacent intervals touch or overlap produces exactly $U$ in $O(k\log k)$ merge time; ensemble inference time is not included in that claim. Open-cell overlap is $L_S<u_j$ and $R_S>l_j$; singleton overlap is $L_S\le c\le R_S$. The implementation uses the inherited explicit float64 threshold-routing model, not arbitrary sklearn float32 inference.

Write the merged components as $[l_1,r_1],\ldots,[l_m,r_m]$, with $r_j<l_{j+1}$. Then
$$
|H|-|U|=\sum_{j=1}^{m-1}(l_{j+1}-r_j)\ge0,
$$
where $|\cdot|$ is Lebesgue length. The length reduction is exactly the internal gap length. Further,
$$
\Pr(Y\in H)-\Pr(Y\in U)=\Pr(Y\in H\setminus U),
$$
at any fixed joint law, including non-exchangeable settings. One must measure this additional miss rate, not infer a coverage gain from width reduction.

As a limiting result, if the base endpoints $L,R$ are continuous with $L\le R$ on $S(v)$, the map $(g,t)\mapsto(1-t)L(g,z)+tR(g,z)$ of the connected set $S(v)\times[0,1]$ is continuous and its image is the union $U$, hence connected. Compactness makes it closed. Thus $U=H$ and there is no possible gap-length gain. Piecewise-continuous models with discontinuous calibration-bin radii require cell-wise treatment; the theorem does not assume they have continuous endpoints.

## 2. Empirical failure decomposition

Let $A=\{Y\in C(G,Z)\}$ and $B=\{-a\le V/G-1\le b\}$. The preceding inclusion yields
$$
M_U=\{Y\notin U(V,Z)\}\subseteq A^c\cup B^c.
$$
Partition the observed miss event into two disjoint mechanisms:
$$
\Pr(M_U)=\Pr(M_U\cap A^c)+\Pr(M_U\cap A\cap B^c).
$$
Proof: split $M_U$ by $A$; $M_U\cap A\cap B=\emptyset$. The identity also holds for $H$. The first term is an actual model-reference miss retained after uncertainty propagation; the second is a miss when the reference model covers but the pair exits the uncertainty region. The terms are an **event attribution** accounting identity, not causal mechanisms or identification of pure measurement error. The R06 upper bound $\Pr(M_U)\le\Pr(A^c)+\Pr(B^c)$ requires no independence, but neither component is universally guaranteed under new domains. Outcome gap hits also reconcile the union/hull coverage difference.

## 3. Independent empirical comparison design

- Source: locked NHANES 2017–18 panel (2,219 adults). Fit the three inherited tree-based methods, T5, Q5, B5, at the fixed prefix of 100 R06 seeds 20261001–20261100. The choice of prefix was made for computational scope, not performance.
- Evaluation: Chile ENS 2016–17, 1,179 strict paired-report participants from the prior-exposed selected outcome sample. No target outcome tuning. Reference report is fasting laboratory glucose; alternative is capillary report. Sample-selection limitations and actual specimen differences remain. DOI 10.17632/3myh3nzcy3.1.
- Scenarios: zero, symmetric 5% and 10%, NHANES III same-visit 90% asymmetric, NHANES III repeat 95% asymmetric, Finland 90% and 95% asymmetric. Pair regimes have different physical meanings; do not pool them or interpret all differences as analytical instrument error. Anchor radii rederived from original archived sources using inherited rank calculation; no adjustment to Chile outcomes.
- Metrics: absolute length of union, interval hull width, internal gap length, number of components, gap-hit event, empirical coverage, reference/naive coverage, exact retained-miss categories, proper interval score only for H. Weighted Chile selected-panel descriptive sensitivity is not national population estimation. Per-seed 2.5/50/97.5 quantiles quantify refitting dispersion; do not describe these as 95% independent population confidence intervals.
- QA: every case checks length identity, subset and coverage identity; every contained pair checks reference-band inclusion; T5 compared against independently queried leaf/calibration cells with exact open/closed endpoint intersections for every seed. At seed 20261001, all three models' H outputs are compared with R06's hull implementation. All zero scenarios verify equality to naive alternative intervals.

## 4. Prospective risk budget (theoretical optional extension, no clinical validation claim)

For a separately justified iid participant calibration sample of size n, condition on the frozen training model and a finite list of K fixed candidate bands/sets. For candidate j, its observed miss count X_j is binomial with population risk p_j under identical calibration/deployment distributions. A one-sided Clopper–Pearson upper confidence limit is $q_j=\mathrm{Beta}^{-1}(1-\gamma/K; X_j+1,n-X_j)$, with $q_j=1$ if $X_j=n$. Each has failure probability at most $\gamma/K$; by the union bound all limits hold simultaneously with probability at least $1-\gamma$. Then select the candidate of minimum observed average length among those with $q_j\le\alpha$, or abstain if none qualify. With probability at least $1-\gamma$ over calibration sampling, the selected candidate has population risk at most $\alpha$ (when a candidate exists). This is not universal coverage; selection of target population/test cohort and candidate construction must be independent of calibration labels. Complex survey records are not presumed iid, so this theorem must not be reported as a formal guarantee on Chile or NHANES without design-appropriate justification. This is a simple finite-candidate Learn-then-Test extension, not a novel general risk-control theorem.

## 5. Literature positioning

- Alwedyan et al. (2026), Bioengineering 13(11):1373, DOI 10.3390/bioengineering13111373. Prior paper evaluated pooled vs hard-age OLS and age partition calibration over NHANES temporal waves; hard-minus-pooled RMSE was +0.0035 and the spread improvement had a paired interval including zero. R07 asks a different question: uncertainty under observed alternative glucose reports, exact measurement-report geometry, source-frozen cross-regime comparisons, and observed gap/failure accounting.
- Collins et al. (2024), TRIPOD+AI statement, BMJ 385:e078378, DOI 10.1136/bmj-2023-078378. Report participants, predictors, target outcomes, missingness, source-frozen model, calibration and limitations.
- Riley et al. (2024), external validation of clinical models, BMJ 384:e074820, DOI 10.1136/bmj-2023-074820. Frozen external evaluation and explicit target setting; refitting is not pure external validation.
- Barber et al. (2023), Conformal prediction beyond exchangeability, Annals of Statistics 51(2):816–845, DOI 10.1214/23-AOS2276. Standard conformal exchangeability need not hold across temporal or country transport.
- Tibshirani et al. (2019), Conformal prediction under covariate shift, NeurIPS 32. Weighted conformal coverage depends on known density-ratio/appropriate weighted exchangeability; covariate-shift hypothesis includes invariant outcome law conditional on predictors. Survey weights are different objects.
- Zargarbashi et al. (2024), Robust Yet Efficient Conformal Prediction Sets, ICML, PMLR 235:17123–17147. https://proceedings.mlr.press/v235/h-zargarbashi24a.html . Prior robust conformal methods; do not claim first robust or first efficient sets.
- Angelopoulos et al. (2024), Conformal Risk Control, ICLR 2024; https://proceedings.iclr.cc/paper_files/paper/2024/hash/f3549ef9b5ff520a7e41ff3cc306ab2b-Abstract-Conference.html . Prior monotone loss control.
- Angelopoulos et al. (2025), Learn then Test: Calibrating Predictive Algorithms to Achieve Risk Control, Annals of Applied Statistics 19(2):1641–1662, DOI 10.1214/24-AOAS1998. Prior high-confidence risk control; multiple-testing interpretation.
- Einbinder et al. (2024), Label Noise Robustness of Conformal Prediction, JMLR 25(328):1–66, https://www.jmlr.org/papers/v25/23-1549.html . Noisy target labels are a distinct issue; measured HbA1c cannot be assumed latent noiseless physiology.
- ADA Professional Practice Committee (2026), Diagnosis and Classification of Diabetes, Diabetes Care 49(Suppl 1):S27–S49, DOI 10.2337/dc26-S002. Glucose represents acute metabolism; HbA1c reflects time-weighted glucose exposure and may be affected by erythrocyte turnover or assay factors. Clinical discordance warrants follow-up. The proposed software is a retrospective uncertainty-research tool, not diagnostic advice or a substitute for testing.
