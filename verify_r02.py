"""Checks saved aggregate R02 outputs against full split summaries (private audit or local regeneration)."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('results',nargs='?',default='results_r02');a=p.parse_args();r=Path(a.results)
d=pd.read_csv(r/'common_split_metrics.csv');s=pd.read_csv(r/'common_aggregate.csv');g=pd.read_csv(r/'common_subgroup.csv')
idx=['seed','cycle','epsilon','method','group','weighting'];keys=idx[1:]
assert len(d)==64000 and not d.duplicated(idx).any()
assert d.seed.nunique()==200 and d.cycle.nunique()==4 and d.method.nunique()==5
q=[c for c in s if c not in keys]
pd.testing.assert_frame_equal(d.groupby(keys)[q].mean().reset_index(),s,check_exact=False,atol=1e-8,rtol=0)
assert (d.coverage_continuum<=d.coverage_all3+1e-9).all()
assert (d.coverage_all3<=d.coverage_worst+1e-9).all()
assert d[q].notna().all().all()
for c in [k for k in q if k.startswith('coverage') or k.endswith('failure_all3') or k=='continuum_empty']:
    assert d[c].between(0,1).all(),c
assert (d.mean_width>=0).all() and (d.mean_interval_score>=d.mean_width-1e-9).all()
t=d[d.method=='partition_envelope'].pivot(index=['seed','cycle','group'],columns='epsilon',values='coverage_continuum')
for eps in [.02,.05,.1]: assert (t[eps]>=t[0]-1e-9).all()
m=json.loads((r/'external_manifest.json').read_text());assert m[0]['eligible']==2332 and m[1]['status']=='REJECTED'
assert (d[d.cycle=='ENSANUT-2020'].query('group=="all"').n==2332).all()
x=d[d.group!='all'].groupby(['seed','cycle','epsilon','method'])[['coverage_all3','coverage_continuum']].min().reset_index()
expected=x.groupby(['cycle','epsilon','method'])[['coverage_all3','coverage_continuum']].agg(['mean',lambda v:v.quantile(.025),lambda v:v.quantile(.975)]).set_axis(['min_all3_mean','min_all3_p025','min_all3_p975','min_cont_mean','min_cont_p025','min_cont_p975'],axis=1).reset_index()
pd.testing.assert_frame_equal(g,expected,check_exact=False,atol=1e-8,rtol=0)
print('PASS: 64,000 rows; unique keys, all 10 aggregate metrics, scenario nesting, finite valid metrics, reference coverage inclusion, group minima/percentiles, external cohort contract.')
