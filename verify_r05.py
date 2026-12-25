"""Independent aggregate/replay check on R05 private aggregate split results."""
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np
def main(out,r04):
    out=Path(out);r04=Path(r04)
    d=pd.read_csv(out/'split_metrics_r05.csv')
    a=pd.read_csv(out/'r05_aggregate.csv')
    key=['wave','model','epsilon','method','group','weighting']
    cols=['n','coverage_continuum','coverage_all3','coverage_zero','mean_width','mean_interval_score','empty_intersection','mae','rmse']
    m=d.groupby(key)[cols].mean().reset_index().merge(a,on=key,suffixes=('_split','_aggregate'),validate='one_to_one')
    assert len(m)==len(a)==1632
    errors={c:float(abs(m[c+'_split']-m[c+'_aggregate']).max()) for c in cols}
    assert max(errors.values())<1e-7,errors
    assert d.seed.nunique()==200
    assert d.groupby(key).seed.nunique().eq(200).all()
    assert d.query("method=='partition_envelope'").empty_intersection.eq(0).all()
    assert (d.coverage_continuum<=d.coverage_all3+1e-9).all()
    p=d[d.wave.isin(['ENSANUT-2020','ENSANUT-2021'])&d.model.isin(['affine_full','affine_fasting','log_fasting','spline_fasting'])].copy()
    p.weighting=p.weighting.replace({'survey_weighted':'blood_weighted'})
    b=pd.read_csv(r04/'split_metrics.csv')
    k=['seed']+key
    j=p.merge(b,on=k,suffixes=('_r05','_r04'),validate='one_to_one')
    mets=['coverage_continuum','coverage_all3','coverage_zero','mean_width','mean_interval_score']
    dif={c:float(abs(j[c+'_r05']-j[c+'_r04']).max()) for c in mets}
    count={c:int((abs(j[c+'_r05']-j[c+'_r04'])>1e-7).sum()) for c in mets}
    # Independently verify design point estimates equal weighted aggregate reports.
    design=pd.read_csv(out/'r05_design.csv')
    z=design[~design.model.str.contains('_minus_')]
    z=z.merge(a.query("wave=='NHANES-2021-23' and weighting=='survey_weighted'"),on=['model','epsilon','method','group'],validate='many_to_one')
    dev=max(abs(float(r['estimate'])-float(r[r['metric']])) for _,r in z.iterrows())
    assert dev<2e-8,dev
    from scipy.stats import t
    hw=(design.upper-design.lower)/2
    assert np.max(abs(hw-t.ppf(.975,design.df)*design.se))<5e-9
    pairs=design[design.model.str.contains('_minus_')];de=[]
    correct={'coverage_difference':'coverage_continuum','width_difference':'mean_width','empty_difference':'empty_intersection','mae_difference':'mae'}
    for _,r in pairs.iterrows():
        z=a.query("wave=='NHANES-2021-23' and weighting=='survey_weighted' and epsilon==.05 and method=='partition_envelope'")
        x=z[(z.model==r.model.split('_minus_')[0])&(z.group==r.group)].iloc[0]
        y=z[(z.model=='affine_fasting')&(z.group==r.group)].iloc[0]
        de.append(abs(r.estimate-(x[correct[r.metric]]-y[correct[r.metric]])))
    assert max(de)<2e-8
    q=dict(design_point_readback_max_error=float(dev),design_pair_readback_max_error=float(max(de)),aggregate_rows=len(a),split_rows=len(d),same_200_seeds_per_cell=True,aggregate_max_absolute_errors=errors,baseline_matched_split_rows=len(j),baseline_max_abs_errors=dif,baseline_differences_above_1e7=count,all_hull_intersections_nonempty=True)
    # Row-level differences are retained as aggregate split counts if threshold behavior changes.
    (out/'r05_replay_qa.json').write_text(json.dumps(q,indent=2)+'\n');print(q)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--r04',required=True);a=p.parse_args();main(a.out,a.r04)
