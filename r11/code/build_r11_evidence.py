import sys,json
from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Rectangle
r=Path(sys.argv[1]);l=Path(sys.argv[2]);plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150,'pdf.fonttype':42})
d=pd.read_csv(r/'r11_decision_aggregate.csv');s=pd.read_csv(r/'r11_decision_splits.csv')
# Example: v=12, left discontinuity at x=10 (open bad cell), right closure at x=15.
fig,ax=plt.subplots(1,2,figsize=(9.2,3.4),constrained_layout=True)
x=np.linspace(10,15,101);ax[0].fill_between(x,5.2,.3*x+2.5,color='#71bfb2',alpha=.6,label='Base interval')
ax[0].fill_between([8,10],[3.5,3.5],[4.7,4.7],color='#d59875',alpha=.55)
ax[0].fill_between([15,16],[5.2,5.2],[6,6],color='#71bfb2',alpha=.6)
ax[0].axhline(5,ls='--',color='.4');ax[0].axhline(7,ls='--',color='.4')
ax[0].plot(15,7,'o',mfc='white',mec='#007a78',ms=8,zorder=5);ax[0].plot(10,4.7,'o',mfc='white',mec='#b05235',ms=7)
ax[0].axvline(12,color='#355e93',ls=':');ax[0].text(12,3.6,'v=12',ha='center',color='#355e93')
ax[0].annotate('Upper limit included\nin closed image',xy=(15,7),xytext=(12.4,7.65),arrowprops=dict(arrowstyle='->',lw=.8),fontsize=9)
ax[0].set(xlabel='Feasible reference report x',ylabel='Response band',xlim=(8,16.4),ylim=(3.2,8.15),title='(a) Open cell, closed image')
ax[1].add_patch(Rectangle((0,0),20,20,facecolor='#aad9cf',alpha=.75));ax[1].plot([20,20],[0,20],color='#b05235',lw=2,ls='--',label='Excluded edge');ax[1].plot([0,20],[20,20],color='#007a78',lw=2,label='Included edge (a < 20%)');ax[1].plot(20,20,'o',mfc='white',mec='#b05235',ms=7)
ax[1].text(9.5,10,'Singleton\npreserved',ha='center',va='center',fontweight='bold');ax[1].text(25,25,'Ambiguous',ha='center');ax[1].set(xlim=(0,32),ylim=(0,32),xlabel='a: upward reference support (%)',ylabel='b: downward support (%)',title='(b) Exact safe rectangle');ax[1].legend(loc='lower right',fontsize=8,frameon=False)
fig.savefig(l/'r11_directional.pdf');plt.close(fig)
# Risk-yield curve; all points are predeclared, no target selection.
fig,axes=plt.subplots(1,2,figsize=(10.1,4.1),constrained_layout=True)
sty={'affine_fasting_certificate':('A5 certificate','#007a78','o'),'tree_cqr_certificate':('T5 certificate','#355e93','s'),'logistic_confidence':('Logistic confidence','#ad5d23','^'),'tree_class_confidence':('Tree confidence','#8a5e94','v'),'logistic_conformal':('Logistic conformal','#ad5d23','D'),'tree_class_conformal':('Tree conformal','#8a5e94','P')}
for ax,(cohort,g) in zip(axes,d.groupby('cohort')):
 for m,(name,col,marker) in sty.items():
  z=g[g.method.eq(m)]
  if m.endswith('certificate'):z=z[z.level.eq(.9)]
  ax.scatter(z.yield_rate*100,z.conditional_wrong*100,color=col,marker=marker,label=name,s=36,alpha=.82,edgecolors='white',linewidths=.4)
  if m.endswith('confidence'):
   z=z.sort_values('level');ax.plot(z.yield_rate*100,z.conditional_wrong*100,color=col,alpha=.55,lw=1)
 ax.set(xlabel='Issued singleton / all cases (%)',ylabel='Wrong / issued (%)',title=cohort,xlim=(-1,104));ax.grid(alpha=.18)
axes[1].legend(frameon=False,fontsize=8,loc='upper left')
fig.savefig(l/'r11_risk_yield.pdf');plt.close(fig)
# Paired split contrasts at source-matched confidence vs certificates.
contr=[]
for name,m in [('A5','affine_fasting'),('T5','tree_cqr')]:
 for cls in ['logistic','tree_class']:
  for (c,a,b),x in s[(s.level==.9)&s.method.isin([m+'_certificate',cls+'_matched_'+m])].groupby(['cohort','a','b']):
   p=x.pivot(index='seed',columns='method',values=['yield_rate','joint_wrong','conditional_wrong'])
   if (cls+'_matched_'+m) not in p.columns.get_level_values(1):continue
   for metric in ['yield_rate','joint_wrong','conditional_wrong']:
    z=(p[metric][m+'_certificate']-p[metric][cls+'_matched_'+m]).dropna()
    contr.append(dict(cohort=c,model=name,comparator=cls,a=a,b=b,metric=metric,n=len(z),mean=z.mean(),p025=z.quantile(.025),p975=z.quantile(.975)))
pd.DataFrame(contr).to_csv(r/'r11_matched_split_contrasts.csv',index=False)
# Main table: fixed 4.36% settings, source-matched logistic and direct conformal comparisons.
def pp(v):return '--' if pd.isna(v) else f'{100*v:.2f}'
rows=[r'\begin{tabular}{llrrrr}\toprule Cohort & Procedure & Source yield & Target yield & Joint wrong & Wrong/issued\\\midrule']
for c,g in d.groupby('cohort'):
 for method,name in [('affine_fasting_certificate','A5 certificate'),('logistic_matched_affine_fasting','Logistic (A5-matched)'),('tree_cqr_certificate','T5 certificate'),('logistic_matched_tree_cqr','Logistic (T5-matched)'),('logistic_conformal','Logistic conformal'),('tree_class_conformal','Tree conformal')]:
  z=g[(g.method==method)&(g.level==.9)&((g.a==.0436)&(g.b==.0436)|g.a.isna())].iloc[0]
  rows.append(f'{c} & {name} & {pp(z.source_yield)} & {pp(z.yield_rate)} & {pp(z.joint_wrong)} & {pp(z.conditional_wrong)}'+r'\\')
 rows.append(r'\midrule')
rows[-1]=r'\bottomrule';rows.append(r'\end{tabular}');(l/'r11_matched_table.tex').write_text('\n'.join(rows))
# Updated overview with correct inventory and disjoint roles.
fig,ax=plt.subplots(figsize=(11.2,4.15));ax.set_xlim(0,12);ax.set_ylim(0,5);ax.axis('off')
def box(x,y,w,h,title,body,color='#e0f0ef'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.07',facecolor=color,edgecolor='#54717b',lw=.8));ax.text(x+.15,y+h-.28,title,weight='bold',fontsize=10,va='top');ax.text(x+.15,y+h-.7,body,fontsize=9,va='top',linespacing=1.35)
box(.1,3.12,3.35,1.56,'Source model + calibration','NHANES J: 2,219 records\n40 frozen 60:20:20 splits\nHeld-out residual ranks')
box(.1,1.08,3.35,1.56,'Disagreement anchors','8,070 nonrepeat paired visits\n3,228 / 3,228 / 1,614\nNot counted as outcomes')
box(4.05,2.08,3.4,1.77,'Closed feasible-set image','Inverse report region → exact set\nGap / directional stability\nIssue category or withhold','#eef1f7')
box(8.1,3.46,3.75,1.34,'Actual paired outcome audit','Chile 1,179 + NHANES III 733\nSubset of full panel')
box(8.1,1.8,3.75,1.34,'Clinical transport inventory','34,513 full + 11,364 reduced\n45,877 outcome records')
box(8.1,.14,3.75,1.34,'Independent sensor audit','613 matched hours; 122 test\nSeparate chronological model','#f5ede0')
for y in [3.9,1.86]:ax.annotate('',xy=(4,2.95),xytext=(3.5,y),arrowprops=dict(arrowstyle='->',color='#506d77',lw=1.4))
for y in [4.1,2.45,.82]:ax.annotate('',xy=(8.05,y),xytext=(7.53,2.95),arrowprops=dict(arrowstyle='->',color='#506d77',lw=1.4))
fig.savefig(l/'r11_framework.pdf',bbox_inches='tight');plt.close(fig)
# EPA figure explicit report containment, width, singleton
e=pd.read_csv(r/'r10_epa_results.csv').query('level==.9 and method in ["naive","fixed_split_risk"]')
fig,axs=plt.subplots(1,3,figsize=(10.4,3.3),constrained_layout=True)
for i,(report,g) in enumerate(e.groupby('report')):
 z=g.set_index('method').loc[['naive','fixed_split_risk']];c=['#007a78','#355e93'][i]
 axs[0].bar(np.arange(2)+i*.31,z.coverage*100,.29,label=report.replace("PA3","PA03").replace("PA5","PA05"),color=c);axs[1].bar(np.arange(2)+i*.31,z.width,.29,label=report.replace("PA3","PA03").replace("PA5","PA05"),color=c)
 k=z.loc['fixed_split_risk'];axs[2].bar(i,k.pair_containment*100,.58,color=c);axs[2].text(i,k.pair_containment*100+2,f'{100*k.pair_containment:.1f}%',ha='center',fontsize=9)
for j,ax in enumerate(axs):
 ax.grid(axis='y',alpha=.15)
 if j<2:ax.set_xticks([.155,1.155],['Naive','Contract'])
axs[0].set(ylabel='Outcome coverage (%)',ylim=(0,108),title='(a) Outcome inclusion');axs[0].legend(frameon=False,fontsize=8)
axs[1].set(ylabel='Mean hull width (native scale)',title='(b) Width burden');axs[2].set(xticks=[0,1],xticklabels=['PA03','PA05'],ylim=(0,110),ylabel='Reference report contained (%)',title='(c) Contract transfer');axs[2].axhline(95,ls=':',color='.55')
fig.savefig(l/'r11_epa.pdf');plt.close(fig)
