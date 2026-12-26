from pathlib import Path
import sys
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=Path(sys.argv[1]);l=Path(sys.argv[2]);plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
d=pd.read_csv(r/'r10_radius_aggregate.csv');dh=pd.read_csv(r/'r10_diabhealth_aggregate.csv');epa=pd.read_csv(r/'r10_epa_results.csv')
fig,axs=plt.subplots(1,3,figsize=(11.4,3.4),constrained_layout=True)
colors={'Chile':'#007a78','NHANES III':'#355e93'}
for c,g in d.query("model=='tree_cqr'").groupby('cohort'):
 axs[0].plot(g.radius*100,g.coverage*100,'o-',label=c,color=colors[c]);axs[1].plot(g.radius*100,g.singleton*100,'o-',label=c,color=colors[c]);axs[0].axhline(90,color='.65',ls=':',lw=.7)
for ax in axs[:2]:
 ax.axvline(4.36,ls='--',color='.55',lw=1);ax.set_xlabel('Stipulated report radius (%)');ax.grid(alpha=.17)
axs[0].set_title('(a) Measured-outcome coverage');axs[0].set_ylabel('Coverage (%)');axs[0].legend(frameon=False,fontsize=8)
axs[1].set_title('(b) Singleton decision yield');axs[1].set_ylabel('Issued singleton (%)')
for model,g in dh.query("cohort=='metadata_aligned' and level==.9").groupby('model'):
 axs[2].plot(g.radius*100,g.coverage*100,'o-',label='Affine' if model.endswith('affine') else 'Tree',color='#007a78' if model.endswith('affine') else '#b05235')
axs[2].axhline(90,color='.65',ls=':',lw=.7);axs[2].set_xlabel('Stipulated report radius (%)');axs[2].set_ylabel('Coverage (%)');axs[2].set_title('(c) Independent DiabHealth');axs[2].legend(frameon=False,fontsize=8);axs[2].grid(alpha=.17)
fig.savefig(l/'r10_decision.pdf',bbox_inches='tight');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(8.9,3.2),constrained_layout=True)
g=epa.query('level==.9 and method in ["naive","fixed_split_risk"]')
for i,(report,x) in enumerate(g.groupby('report')):
 x=x.set_index('method').loc[['naive','fixed_split_risk']]
 axs[0].bar(np.arange(2)+i*.33,x.coverage*100,.3,label=report,color=['#007a78','#355e93'][i]);axs[1].bar(np.arange(2)+i*.33,x.width,.3,label=report,color=['#007a78','#355e93'][i])
for ax in axs:
 ax.set_xticks([.165,1.165],['Naive','Contract']);ax.grid(axis='y',alpha=.2);ax.legend(frameon=False)
axs[0].set_ylim(0,105);axs[0].set_ylabel('Held-out coverage (%)');axs[1].set_ylabel('Mean hull width (native scale)');axs[0].set_title('(a) Coverage');axs[1].set_title('(b) Width burden')
fig.savefig(l/'r10_epa.pdf',bbox_inches='tight');plt.close(fig)
def f(x,p=100):return '--' if pd.isna(x) else f'{x*p:.2f}'
comp=pd.read_csv(r/'r10_decision_aggregate.csv');comp=comp.query("level==.9 and model=='affine_fasting'")
names={'naive_bins':'Naive bins','report_resampled':'Report resampling','residual_two_interval':'Two-interval residual','sym_fixed':'Fixed symmetric','sym_selected':'Selected symmetric'}
s=[r'\begin{tabular}{llrrrrr}\toprule Cohort & Method & Coverage & Singleton & Joint wrong & Wrong / issued & Width\\\midrule']
for cohort,g in comp.groupby('cohort'):
 for method,name in names.items():
  x=g[g.method.eq(method)].iloc[0]
  s.append(f'{cohort} & {name} & {f(x.coverage)} & {f(x.singleton)} & {f(x.joint_wrong)} & {f(x.wrong_given_singleton)} & {f(x.width,1)}'+r'\\')
 s.append(r'\midrule')
s[-1]=r'\bottomrule';s.append(r'\end{tabular}');(l/'r10_decision_table.tex').write_text('\n'.join(s))
# Detailed summary rows for each level, model, method (all rendered)
d=pd.read_csv(r/'r10_decision_aggregate.csv');nms=names|{'naive_global':'Naive global','asym_fixed':'Fixed asymmetric','asym_selected':'Selected asymmetric'}
s=[r'\begin{longtable}{llrrrrrr}\caption{Decision audit across 40 source splits: outcome and category coverage, singleton yield, joint wrong-singleton risk and width. Percentages except width.}\\\toprule Cohort/model & Method & Level & Cov. & Cat. cov. & Single & Wrong & Width\\\midrule\endfirsthead\toprule Cohort/model & Method & Level & Cov. & Cat. cov. & Single & Wrong & Width\\\midrule\endhead\bottomrule\endfoot']
for (c,m,lev),g in d.groupby(['cohort','model','level']):
 for i,x in enumerate(g.itertuples()):
  s.append(f'{c}, {"A5" if m=="affine_fasting" else "T5"}'*(i==0)+f' & {nms[x.method]} & {lev*100:.0f} & {f(x.coverage)} & {f(x.category_coverage)} & {f(x.singleton)} & {f(x.joint_wrong)} & {f(x.width,1)}'+r'\\')
 s.append(r'\midrule')
s.append(r'\end{longtable}');(l/'s_r10_decision.tex').write_text('\n'.join(s))
# Paired split sensitivity: preserve matched split identifiers.
x=comp=pd.read_csv(r/'r10_decision_splits.csv')
x=x[x.level.eq(.9)].pivot(index=['seed','cohort','model'],columns='method',values=['coverage','singleton','joint_wrong','width'])
contrasts=[]
for (cohort,model),g in x.groupby(level=['cohort','model']):
 for comparator in ('naive_bins','report_resampled','residual_two_interval','sym_fixed','asym_selected'):
  for met in ('coverage','singleton','joint_wrong','width'):
   z=g[met]['sym_selected']-g[met][comparator]
   contrasts.append(dict(cohort=cohort,model=model,comparator=comparator,metric=met,n=len(z),mean=z.mean(),p025=z.quantile(.025),p975=z.quantile(.975)))
pd.DataFrame(contrasts).to_csv(r/'r10_paired_contrasts.csv',index=False)
