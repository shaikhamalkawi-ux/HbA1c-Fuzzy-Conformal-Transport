from pathlib import Path
import json,sys,hashlib
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(sys.argv[1]);T=Path(sys.argv[2]);B=Path(sys.argv[3]);O=Path(sys.argv[4])
models={'affine_full':'A4','affine_fasting':'A5','log_fasting':'L5','spline_fasting':'S5','gam_fasting':'G5','tree_cqr':'T5','qrf5':'Q5','boost5':'B5'}
order=list(models);q=json.loads((R/'run_QA.json').read_text());assert q['completed_seeds']==200
checks={};keys={'transport':['model','scenario','wave','group','weighting','n'],'paired':['model','scenario','group','n'],'china':['model','scenario','group','n'],'secondary':['cohort_model','group','n'],'new_ensembles_prior':['model','wave','group','weighting','n']}
for name,k in keys.items():
 d=pd.read_csv(R/(name+'_splits.csv'));a=pd.read_csv(R/(name+'_aggregate.csv'));assert d.groupby(k).seed.nunique().eq(200).all() and not d.duplicated(['seed']+k).any()
 vals=[c for c in a.columns if c not in k]
 b=d.groupby(k)[vals].mean().reset_index().merge(a,on=k,suffixes=('_x','_y'),validate='one_to_one');assert len(b)==len(a)
 maxerr=max(np.nanmax(abs(b[c+'_x']-b[c+'_y'])) for c in vals);assert maxerr<1e-7
 assert d.coverage.between(0,1).all() and d.width.ge(0).all()
 checks[name]={'cells':len(a),'split_rows':len(d),'aggregate_max_error':float(maxerr),'seeds_per_cell':200}
p=pd.read_csv(R/'paired_splits.csv');s=p[p.pair_containment.notna()];assert ((1-s.coverage)<=s.reference_miss+1-s.pair_containment+1e-8).all();checks['paired_union_bound_checks']=len(s)
a=pd.read_csv(R/'transport_aggregate.csv');pp=pd.read_csv(R/'paired_aggregate.csv');design=pd.read_csv(R/'historical_design.csv');z=design[~design.model.str.contains('_minus_')].merge(a.query("weighting=='weighted' and group=='all'"),on=['wave','model','scenario'],validate='many_to_one');dev=max(abs(r.estimate-r[r.metric]) for _,r in z.iterrows());assert dev<1e-7;checks['design_readback_max_error']=dev
base=pd.read_csv(B/'r05_aggregate.csv');old=pd.read_csv(B/'split_metrics_r05.csv');assert old.seed.nunique()==200;checks['R05_archived_results']={'aggregate_rows':len(base),'split_rows':len(old),'sha256':hashlib.sha256((B/'r05_aggregate.csv').read_bytes()).hexdigest(),'status':'retained, not recomputed'}
# Paired split intervals are descriptive; no false independent-split CI.
x=p.query("group=='all'");pv=x.pivot(index=['seed','model'],columns='scenario',values=['coverage','width','interval_score']);rows=[]
for mod in order:
 d=pv.xs(mod,level='model')
 for sc in ['fixed5','III_same90_asym','III_repeat95_asym']:
  for met in ['coverage','width','interval_score']:
   diff=d[(met,sc)]-d[(met,'naive_alt')];rows.append([mod,sc,met,diff.mean(),diff.quantile(.025),diff.quantile(.975),int((diff>0).sum())])
pd.DataFrame(rows,columns=['model','scenario','metric','delta_mean','split_p025','split_p975','positive_splits']).to_csv(O/'paired_split_contrasts.csv',index=False)
# Compare R05/new models in clean mode on four archived targets (clean old results only).
oldc=base.query("epsilon==0 and method=='partition_envelope' and group=='all' and weighting=='unweighted'").copy();oldc=oldc[['wave','model','n','coverage_continuum','mean_width','mean_interval_score','mae','rmse']].rename(columns={'coverage_continuum':'coverage','mean_width':'width','mean_interval_score':'interval_score'});oldc['origin']='R05_inherited'
newc=pd.read_csv(R/'new_ensembles_prior_aggregate.csv').query("group=='all' and weighting=='unweighted'")[oldc.columns[:-1]].copy();newc['origin']='R06_new_model';pd.concat([oldc,newc]).to_csv(O/'prior_waves_clean_comparison.csv',index=False)
(O/'independent_QA.json').write_text(json.dumps(checks,indent=2))
def tex_table(path,caption,label,head,rows,col='lrrrrrrrr',wide=False):
 typ='table*' if wide else 'table'
 txt='\\begin{'+typ+'}[t]\\centering\\caption{'+caption+'}\\label{'+label+'}\\small\n\\setlength{\\tabcolsep}{3pt}\\begin{tabular}{'+col+'}\\toprule\n'+' & '.join(head)+'\\\\\\midrule\n'+'\n'.join(' & '.join(map(str,row))+'\\\\' for row in rows)+'\n\\bottomrule\\end{tabular}\\end{'+typ+'}\n'
 (T/path).write_text(txt)
flow=json.loads((R/'cohort_flow.json').read_text());names=list(flow['historical'])+['Chile-selected'];n=[v['n'] for v in flow['historical'].values()]+[flow['Chile']]
tex_table('cohorts_r06.tex','Additional complete-panel target records; Chile selected.','tab:cohorts',['Target','Eligible','Known pregnant'],[[w.replace('US-',''),nn,flow['historical'].get(w,{}).get('pregnancy_yes','--')] for w,nn in zip(names,n)],'lrr')
a0=a.query("group=='all' and weighting=='unweighted' and scenario=='clean'");pvt=a0.pivot(index='wave',columns='model',values='coverage')
tex_table('historic_r06.tex','Reference-report coverage (\%) on new complete-panel target records, 200 split means.','tab:history',['Target']+list(models.values()),[[w.replace('US-','').replace('Chile-selected','Chile')]+[f'{100*pvt.loc[w,m]:.1f}' for m in order] for w in names],'lrrrrrrrr',True)
scs=['reference','naive_alt','fixed5','III_same90_asym','III_repeat95_asym'];labels=['Reference $C(g)$','Alternative $C(v)$','Fixed 5\\%','III same 90\\% asym.','III repeat 95\\% asym.']
def get(m,s):return pp.query("model==@m and scenario==@s and group=='all'").iloc[0]
pr=[]
for s,lab in zip(scs,labels):
 pr.append([lab]+[f'{100*get(m,s).coverage:.1f}/{get(m,s).width:.2f}' for m in ['affine_fasting','tree_cqr','qrf5','boost5']])
tex_table('paired_r06.tex','Selected Chile, 1,179 real paired reports: coverage (\%)/mean interval width (HbA1c percentage points).','tab:pair',['Scenario','A5','T5','Q5','B5'],pr,'lrrrr',True)
an=json.loads((R/'anchors.json').read_text());pcts=an['Chile_pair_containment'];al,ah=an['radii']['III_same90_asym'];a5=get('affine_fasting','III_same90_asym');q5=get('qrf5','III_same90_asym');na=get('affine_fasting','naive_alt');c=pd.read_csv(R/'china_aggregate.csv')
def ch(m,g):return c.query("model==@m and group==@g and scenario=='clean'").iloc[0].coverage
mac={'ChileFive':f'{pcts["fixed5"]*100:.2f}\\%','ChileAnchor':f'{pcts["III_same90_asym"]*100:.2f}\\%','AAnchorCov':f'{a5.coverage*100:.2f}\\%','QAnchorCov':f'{q5.coverage*100:.2f}\\%','AAnchorWidth':f'{a5.width:.2f}','QAnchorWidth':f'{q5.width:.2f}','AnchorLow':f'$-{100*al:.2f}\\%$','AnchorHigh':f'$+{100*ah:.2f}\\%$','ANaiveCov':f'{na.coverage*100:.2f}\\%','ANaiveWidth':f'{na.width:.2f}','ChinaA':f'{ch("A4","all")*100:.2f}\\%','ChinaQ':f'{ch("qrf4","all")*100:.2f}\\%','ChinaQT':f'{ch("qrf4","T2D")*100:.2f}\\%','MXSupport':f'{pd.read_csv(R/"ensanut_support.csv").eligible_support_only.sum():,}'}
(T/'numbers_r06.tex').write_text('\n'.join('\\newcommand{\\'+k+'}{'+v+'}' for k,v in mac.items())+'\n')
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
cats=['fixed5','Finland90_sym','III_same90_asym','III_repeat95_asym'];labs=['Fixed ±5%','Finland 90% sym.','III same 90% asym.','III repeat 95% asym.'];fig,ax=plt.subplots(figsize=(3.45,2.25));v=[100*pcts[x] for x in cats];bars=ax.barh(labs,v,color=['#8b99a8','#537b9b','#267a77','#b97c4d']);ax.invert_yaxis();ax.set_xlim(0,105);ax.set_xlabel('Observed pair containment (%)');ax.axvline(90,ls='--',lw=.8,color='black')
for b0,x in zip(bars,v):ax.text(x+1,b0.get_y()+b0.get_height()/2,f'{x:.1f}',va='center',fontsize=8)
fig.tight_layout(pad=.5);fig.savefig(T/'anchors.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(3.45,2.5));colors=['#526680','#a56137','#217a70','#8b578e']
for mod,col in zip(['affine_fasting','tree_cqr','qrf5','boost5'],colors):
 x=[get(mod,s).width for s in scs[1:]];y=[100*get(mod,s).coverage for s in scs[1:]];ax.plot(x,y,'o-',color=col,label=models[mod],ms=3,lw=1.2)
ax.axhline(90,ls='--',color='black',lw=.8);ax.set_xlabel('Mean width (HbA1c pp)');ax.set_ylabel('Observed coverage (%)');ax.legend(ncol=2,fontsize=8,loc='lower right');fig.tight_layout(pad=.5);fig.savefig(T/'tradeoff.pdf');plt.close(fig)
print(json.dumps(checks,indent=2));print(mac)
