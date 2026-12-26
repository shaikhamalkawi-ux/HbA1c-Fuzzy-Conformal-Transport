from pathlib import Path
import pandas as pd,json
P=Path(__file__).resolve().parent.parent;R=P/'results';L=P/'latex'
MODE={'affine_full':'A4','affine_fasting':'A5','log_fasting':'L5','spline_fasting':'S5','gam_fasting':'G5','tree_cqr':'T5','qrf5':'Q5','boost5':'B5'}
def esc(t):return str(t).replace('_',r'\_').replace('%',r'\%').replace('<',r'$<$').replace('>=',r'$\ge$').replace('&',r'\&')
def long(file,caption,header,rows,align):
  lines=[r'\begin{small}',r'\setlength{\tabcolsep}{4pt}',r'\begin{longtable}{'+align+'}',r'\caption{'+caption+r'}\\',r'\toprule',' & '.join(header)+r'\\ \midrule\endfirsthead',r'\toprule',' & '.join(header)+r'\\ \midrule\endhead']
  lines += [' & '.join(map(str,row))+r'\\' for row in rows]
  lines += [r'\bottomrule',r'\end{longtable}',r'\end{small}']
  (L/file).write_text('\n'.join(lines)+'\n')
pct=lambda x:f'{100*x:.2f}'; f=lambda x:f'{x:.3f}'
d=pd.read_csv(R/'risk_budget_fixed.csv').query("group=='all'");rows=[]
for _,x in d.iterrows():
 rows += [[MODE[x.model],'Chile' if x.cohort.startswith('Chile') else 'III',f'{x.alpha:.2f}/{x.delta:.2f}',pct(x.pair_containment),pct(x.hull_coverage),f(x.hull_width),f(x.hull_score),pct(x.uniform_coverage),f(x.uniform_width)]]
long('s_risk_fixed.tex','Fixed allocations; target actual-pair metrics, 100 source splits, primary unweighted all-person view.','Model Cohort Allocation PairCov HullCov Width Score UniformCov UniformWidth'.split(),rows,'lllrrrrrr')
d=pd.read_csv(R/'risk_budget_selected.csv');rows=[]
for _,x in d.iterrows():
 rows += [[MODE[x.model],'Chile' if x.cohort.startswith('Chile') else 'III',esc(x.group),int(x.n),pct(x.hull_coverage),f(x.hull_width),pct(x.uniform_coverage),f(x.uniform_width),pct(x.pair_containment)]]
long('s_risk_groups.tex','Selected procedures by age and sex, descriptive percentages, not independent group guarantees.','Model Cohort Group N HullCov Width UniformCov UWidth PairCov'.split(),rows,'lllrrrrrr')
d=pd.read_csv(R/'nhanes3_clean_aggregate.csv');rows=[]
for _,x in d.iterrows():
 rows += [[MODE[x.model],esc(x.group),int(x.n),pct(x.coverage),f(x.width),f(x.interval_score),f(x.mae),f(x.rmse)]]
long('s_nhanes3.tex','NHANES III repeat examination, all models and recorded groups. Coverage in percent; other outcome metrics in HbA1c percentage units.','Model Group N Cov Width Score MAE RMSE'.split(),rows,'llrrrrrr')
d=pd.read_csv(R/'union_r07_aggregate.csv').query("group=='all' and weighting=='unweighted'");rows=[]
for _,x in d.iterrows():
 rows += [[MODE[x.model],esc(x.scenario),pct(x.containment),pct(x.coverage_reference),pct(x.coverage_naive),pct(x.coverage_hull),f(x.mean_union_length),pct(x.miss_hull_given_refmiss_contribution),pct(x.miss_hull_given_refcover_outside_contribution)]]
long('s_union.tex','Union audit all scenarios, Chile-selected pairs. Miss components are mutually exclusive observed events, not causal attribution.','Model Scenario PairCov RefCov AltCov HullCov Length RefMiss Outside'.split(),rows,'llrrrrrrr')
rows=[]
for c,g in [('bangladesh','strict_all'),('india','strict_all'),('japan','strict_all'),('dalian','biochemical_all')]:
 d=pd.read_csv(R/(c+'_aggregate.csv')).query("scenario=='clean'").pivot(index=['model','group','n'],columns='metric',values='mean_over_source_splits').reset_index()
 for _,x in d.iterrows():rows.append([c.title(),x.model,esc(x.group),int(x.n),pct(x.coverage),f(x.width),f(x.interval_score),f(x.mae),f(x.rmse)])
long('s_reduced.tex','Reduced-input clean external comparisons, no duration imputation. India and Bangladesh 200 seeds; Japan and Dalian 100.','Cohort Model Group N Cov Width Score MAE RMSE'.split(),rows,'lllrrrrrr')
d=pd.read_csv(R/'risk_budget_bootstrap.csv');rows=[]
for _,x in d.iterrows():
 scale=100 if 'coverage' in x.metric or 'containment' in x.metric else 1
 rows.append([MODE[x.model],'Chile' if x.cohort.startswith('Chile') else 'III',esc(x.metric),f'{scale*x["mean"]:.3f}',f'{scale*x.p025:.3f}',f'{scale*x.p975:.3f}'])
long('s_bootstrap.tex','Selected sample, 2,000 row resamples conditional on source split-averaged scores; coverage differences in percentage points. NOT survey design intervals.','Model Cohort Metric Mean P2.5 P97.5'.split(),rows,'lllrrr')
