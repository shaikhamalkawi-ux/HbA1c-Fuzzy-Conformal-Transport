"""Derive publication table and sensitivity plot from R09 split-level results."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);p.add_argument('--latex',required=True);p.add_argument('--qa',required=True);a=p.parse_args();r=Path(a.results);l=Path(a.latex);qa=Path(a.qa)
    old=pd.read_csv(r/'r08_comparison_splits.csv');new=pd.read_csv(r/'r09_comparison_splits.csv');key=['seed','bootstrap','model','cohort','level','method']
    z=old.merge(new,on=key,suffixes=('_8','_9'),validate='one_to_one');assert len(z)==len(old)==6080
    v=[c for c in old.columns if c not in key]
    for c in v:assert np.allclose(z[c+'_8'],z[c+'_9'],rtol=1e-9,atol=1e-10,equal_nan=True),c
    a8=pd.read_csv(r/'r08_assay_splits.csv');a9=pd.read_csv(r/'r09_assay_splits.csv')
    pd.testing.assert_frame_equal(a8,a9,check_exact=False,rtol=1e-9,atol=1e-10)
    a8=pd.read_csv(r/'r08_comparison_aggregate.csv');a9=pd.read_csv(r/'r09_comparison_aggregate.csv')
    pd.testing.assert_frame_equal(a8[~a8.bootstrap].reset_index(drop=True),a9[~a9.bootstrap].reset_index(drop=True),check_exact=False,rtol=1e-9,atol=1e-10)
    s=pd.read_csv(r/'r09_multilayer_sensitivity.csv');ss=s[s.metric.eq('score')].copy()
    labels={'sym_fixed':'Symmetric fixed','asym_fixed':'Asymmetric fixed','asym_selected':'Asymmetric selected','uniform_width':'Uniform widening','report_resampled':'Report resampling','local_normalized':'Local normalized','weighted_unlabeled':'Estimated weighting','naive_bins':'Naive bins'}
    models={'affine_fasting':'A5','tree_cqr':'T5'}
    rows=[]
    for m in models:
      for c in ['Chile','NHANES III']:
        for method in labels:
          x=ss[(ss.model==m)&(ss.cohort==c)&(ss.comparator==method)].iloc[0]
          rows.append(f"{models[m]} {c}&{labels[method]}&{x.replicates:d}&{x.mean_diff:+.3f}&[{x.p025:+.3f}, {x.p975:+.3f}]\\\\")
    out=r"""\begin{longtable}{llrrr}
\caption{Refit-and-resample sensitivity, selected symmetric hull minus comparator interval score at nominal 90\%. Mean and empirical central 95\% range, finite paired replicates. Negative favors the selected hull on this score.}\label{s_r09_boot}\\
\toprule Model / cohort & Comparator & Finite & Mean & 2.5--97.5 pct.\\\midrule\endfirsthead
\toprule Model / cohort & Comparator & Finite & Mean & 2.5--97.5 pct.\\\midrule\endhead
"""
    (l/'s_r09_bootstrap.tex').write_text(out+'\n'.join(rows)+'\n'+r'\bottomrule\end{longtable}'+'\n')
    plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.edgecolor':'#263238','axes.labelcolor':'#172b38','xtick.color':'#172b38','ytick.color':'#172b38','pdf.fonttype':42})
    fig,axs=plt.subplots(2,2,figsize=(9,5.5),sharex=True,sharey=True)
    order=['sym_fixed','uniform_width','report_resampled','local_normalized']
    for i,m in enumerate(models):
      for j,c in enumerate(['Chile','NHANES III']):
        ax=axs[i,j];q=ss[(ss.model==m)&(ss.cohort==c)].set_index('comparator').loc[order]
        y=np.arange(len(order));mean=q.mean_diff.to_numpy()
        ax.errorbar(mean,y,xerr=[mean-q.p025,q.p975-mean],fmt='o',color='#155471',ecolor='#155471',elinewidth=1.7,capsize=3,markersize=5)
        ax.axvline(0,color='#30383c',ls='--',lw=1);ax.set_yticks(y,labels=[labels[k] for k in order]);ax.set_ylim(3.5,-.5)
        ax.set_title(f'{models[m]} — {c}',loc='left',fontsize=10,fontweight='bold')
        ax.grid(axis='x',alpha=.18);ax.spines[['top','right']].set_visible(False)
        ax.set_xlim(-2.45,1.65)
        if i==1:ax.set_xlabel('Selected hull − comparator interval score')
    fig.subplots_adjust(left=.22,right=.99,bottom=.11,top=.93,hspace=.30,wspace=.12)
    fig.savefig(l/'r09_resampling.pdf',bbox_inches='tight',pad_inches=.06);plt.close(fig)
    qa8=json.loads((r/'r08_comparison_QA.json').read_text());qa9=json.loads((r/'r09_comparison_QA.json').read_text())
    report={'R08_split_rows_replicated':len(z),'numeric_fields_per_row':len(v),'numeric_field_matches':len(z)*len(v),'assay_rows_replicated':len(a8) if False else len(pd.read_csv(r/'r09_assay_splits.csv')),'primary_aggregate_rows_matched':len(a8[~a8.bootstrap]),'new_bootstrap_replicates':qa9['bootstrap_replicates']-qa8['bootstrap_replicates'],'all_bootstrap_replicates':qa9['bootstrap_replicates'],'additional_inclusion_checks':qa9['inclusion_checks']-qa8['inclusion_checks'],'all_inclusion_checks':qa9['inclusion_checks'],'source_n':qa9['source_n'],'anchor_n':qa9['anchor_n'],'targets':qa9['targets'],'passed':True}
    (qa/'R08_R09_reconciliation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
if __name__=='__main__':main()
