import pandas as pd,numpy as np,json,sys
from pathlib import Path
r=Path(sys.argv[1]);t=Path(sys.argv[2]);o=Path(sys.argv[3]);m={'affine_full':'A4','affine_fasting':'A5','log_fasting':'L5','spline_fasting':'S5','gam_fasting':'G5','tree_cqr':'T5','qrf5':'Q5','boost5':'B5','qrf4':'Q4','boost4':'B4'}
def tab(filename,caption,cols,rows,align):
 def fmt(x):
  if isinstance(x,str):return x.replace('_','\\_').replace('%','\\%')
  return str(x)
 text='\\begin{longtable}{'+align+'}\n\\caption{'+caption+'}\\\\\\toprule\n'+' & '.join(cols)+'\\\\\\midrule\\endfirsthead\n\\toprule '+' & '.join(cols)+'\\\\\\midrule\\endhead\n'+'\n'.join(' & '.join(fmt(x) for x in row)+'\\\\' for row in rows)+'\n\\bottomrule\\end{longtable}\n';(t/filename).write_text(text)
a=pd.read_csv(r/'transport_aggregate.csv');a=a.query("group=='all' and weighting=='unweighted'")
tab('s_transport.tex','New wave-specific unweighted outcomes. Common 5\% interval is offline; clean Q5/B5 only. Width and errors in HbA1c percentage points.',['Wave','Model','Endpoint','N','Cov. (\%)','Width','Score','MAE'],[[z.wave,z.model if z.model not in m else m[z.model],z.scenario,z.n,f'{100*z.coverage:.2f}',f'{z.width:.3f}',f'{z.interval_score:.3f}',f'{z.mae:.3f}'] for z in a.itertuples()],'lllr rrrr'.replace(' ',''))
b=pd.read_csv(r/'paired_aggregate.csv').query("group=='all'")
tab('s_paired.tex','Real alternative-report evaluation across every frozen scenario; reference and naive alternative have no contract containment.',['Model','Scenario','Cov. (\%)','Width','Score','Pair in (\%)','Risk bound (\%)'],[[m[z.model],z.scenario,f'{100*z.coverage:.2f}',f'{z.width:.3f}',f'{z.interval_score:.3f}','--' if pd.isna(z.pair_containment) else f'{100*z.pair_containment:.2f}','--' if pd.isna(z.reference_miss) else f'{100*min(1,z.reference_miss+1-z.pair_containment):.2f}'] for z in b.itertuples()],'llrrrrr')
d=pd.read_csv(r/'historical_design.csv').query("metric=='coverage' and scenario=='clean' and model in ['affine_fasting','qrf5','boost5','qrf5_minus_A5','boost5_minus_A5']")
tab('s_design.tex','Design-based conditional coverage and paired differences (percentage points), full positive fasting-weight PSU frame. Individual 95\% intervals; comparisons descriptive, not multiplicity-adjusted discoveries.',['Wave','Model','Estimate','95\% lower','95\% upper','df'],[[z.wave,m.get(z.model,z.model.replace('qrf5','Q5').replace('boost5','B5')),f'{100*z.estimate:.2f}',f'{100*z.lower:.2f}',f'{100*z.upper:.2f}',z.df] for z in d.itertuples()],'llrrrr')
a=pd.read_csv(o/'prior_waves_clean_comparison.csv')
tab('s_prior.tex','Prior-wave reference-report evaluations: six R05 families inherited verbatim, two new R06 ensembles. No R05 target evaluation rerun.',['Wave','Model','Origin','Cov. (\%)','Width','Score','MAE'],[[z.wave,m[z.model],z.origin,f'{100*z.coverage:.2f}',f'{z.width:.3f}',f'{z.interval_score:.3f}',f'{z.mae:.3f}'] for z in a.itertuples()],'lllrrrr')
c=pd.read_csv(r/'china_aggregate.csv');s=pd.read_csv(r/'secondary_aggregate.csv')
rows=[[m.get(z.model,z.model),z.scenario,z.group,z.n,f'{100*z.coverage:.2f}',f'{z.width:.3f}',f'{z.interval_score:.3f}'] for z in c.itertuples()]
rows.extend([[z.cohort_model,'clean',z.group,z.n,f'{100*z.coverage:.2f}',f'{z.width:.3f}',f'{z.interval_score:.3f}'] for z in s.itertuples()])
tab('s_secondary.tex','Reduced-feature and distinct aggregation sensitivity. DiabetIA rows are processed windows, not encounters; no population inference.',['Model/source','Endpoint','Group','N','Cov. (\%)','Width','Score'],rows,'lllrrrr')
sc=json.loads((r/'anchors.json').read_text())
tab('s_anchors.tex','Order-statistic directional contracts and actual Chile selected panel containment, not outcome coverage.',['Scenario','Lower radius (\%)','Upper radius (\%)','Chile pair containment (\%)'],[[k,f'{100*v[0]:.2f}',f'{100*v[1]:.2f}',f'{100*sc["Chile_pair_containment"][k]:.2f}'] for k,v in sc['radii'].items()],'lrrr')
