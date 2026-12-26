from pathlib import Path
import argparse,pandas as pd,numpy as np
def table(path,caption,head,rows,align,label=None):
    content=r'\begin{table}[htbp]\centering'+'\n'+r'\caption{'+caption+'}\n'+(r'\label{'+label+'}\n' if label else '')+r'\small\setlength{\tabcolsep}{4pt}\begin{tabular}{'+align+'}\n'+r'\toprule'+'\n'+' & '.join(head)+r'\\ \midrule'+'\n'+'\n'.join(' & '.join(map(str,row))+r'\\' for row in rows)+'\n'+r'\bottomrule\end{tabular}\end{table}'+'\n'
    path.write_text(content)
def tri(r): return f'{100*r.coverage_all:.1f} / {r.width:.2f} / {r.score:.2f}'
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--results',required=True);ap.add_argument('--latex',required=True);ap.add_argument('--supp',action='store_true');a=ap.parse_args();r=Path(a.results);l=Path(a.latex)
    d=pd.read_csv(r/'r08_comparison_aggregate.csv');d=d[~d.bootstrap]
    order=['naive_bins','naive_global','report_resampled','local_normalized','weighted_unlabeled','uniform_width','sym_fixed','asym_fixed','sym_selected','asym_selected']
    labels=['Naive bins','Naive global','Report resampling','Local normalized','Weighted unlabeled','Uniform width','Sym. fixed','Asym. fixed','Sym. selected','Asym. selected']
    cols=[('affine_fasting','Chile'),('affine_fasting','NHANES III'),('tree_cqr','Chile'),('tree_cqr','NHANES III')]
    def vals(q,k):return [tri(q[(q.method==k)&(q.model==m)&(q.cohort==c)].iloc[0]) for m,c in cols]
    for level,name in [(.9,'r08_comparison_table'),(.8,'s_r08_level80'),(.95,'s_r08_level95')]:
        q=d[d.level==level]
        table(l/(name+'.tex'),f'{level*100:.0f}\\% nominal coverage sensitivity (40 source splits). Cells: coverage (percent, all outcomes), issued width (HbA1c pp), issued interval score.','Method|A5 Chile|A5 NHANES III|T5 Chile|T5 NHANES III'.split('|'),[[lab]+vals(q,k) for k,lab in zip(order,labels)],'lrrrr',name)
    q=d[d.level==.9];b=pd.read_csv(r/'r08_multilayer_sensitivity.csv')
    rows=[]
    for m,c in cols:
        for cmp in ['uniform_width','report_resampled','local_normalized']:
            x=b[(b.model==m)&(b.cohort==c)&(b.comparator==cmp)&(b.metric=='score')].iloc[0]
            rows.append([('A5' if m=='affine_fasting' else 'T5')+' '+c,labels[order.index(cmp)],str(int(x.replicates)),f'{x.mean_diff:+.3f}',f'[{x.p025:+.3f}, {x.p975:+.3f}]'])
    table(l/'s_r08_bootstrap.tex','Multilayer empirical resampling: selected symmetric hull minus comparator interval score. Negative is favorable to hull; finite paired replicates only. Percentile range is not a population confidence interval.',['Model / cohort','Comparator','Finite','Mean','2.5--97.5 pct.'],rows,'llrrr','s_r08_boot')
    ad=pd.read_csv(r/'r08_assay_aggregate.csv')
    rows=[]
    for code,name in [(1,'Diamat 1'),(2,'Diamat 2'),(3,'Diamat 3'),(4,'Affinity')]:
        t=ad[ad.method_code==code];n=int(t.n.iloc[0]);rows.append([name,n]+[tri(t[(t.method==k)&(t.model==m)].iloc[0]) for m in ('affine_fasting','tree_cqr') for k in ('naive_bins','sym_selected')])
    table(l/'s_r08_assay.tex','Historical HbA1c method-code sensitivity on the 733 same-visit pairs (40 splits). Cells: coverage percent / width pp / score. Methods are distinct observed strata, not an assay conversion experiment.',['Assay code','N','A5 naive','A5 hull','T5 naive','T5 hull'],rows,'lrrrrr','s_r08_assay')
    rows=[]
    for level in (.8,.9,.95):
      for m,c in cols:
        x=d[(d.level==level)&(d.model==m)&(d.cohort==c)&(d.method=='sym_selected')].iloc[0]
        w=d[(d.level==level)&(d.model==m)&(d.cohort==c)&(d.method=='weighted_unlabeled')].iloc[0]
        rows.append([f'{level:.0%}'.replace('%',r'\%'),('A5' if m=='affine_fasting' else 'T5')+' '+c,f'{100*x.width_gt_3:.2f}',f'{100*x.issued:.2f}',f'{100*w.issued:.2f}',f'{w.weight_ess:.1f}'])
    table(l/'s_r08_issued.tex','Conditional issued-width burden and issuance. Weighted ESS is the mean calibration effective sample size (clipped estimated weights).',['Nominal','Model / cohort','Hull width $>3$ (\\%)','Hull issued (\\%)','Weighted issued (\\%)','ESS'],rows,'llrrrr','s_r08_issued')
if __name__=='__main__':main()
