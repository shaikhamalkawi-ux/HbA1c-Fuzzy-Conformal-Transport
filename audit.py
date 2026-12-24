"""Frozen-source interval transport audit; aggregate outputs only.
All perturbations are hypothetical multiplicative fasting-glucose errors,
not empirically estimated laboratory uncertainties or clinical recommendations.
"""
import argparse, json, math, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from download_data import CYCLES, download

FEATURES=['RIDAGEYR','BMXBMI','LBXGLU','LBXTR']
BINS=np.array([-np.inf,100.,126.,np.inf])
EPS=(0.,.02,.05,.10)
METHODS=('global','glucose_mondrian','global_envelope','center_bin_envelope','partition_envelope')
GROUPS=('all','20-39','40-64','65+')

def cohort(cache, cycle):
    _,s=CYCLES[cycle]
    cols={'DEMO':['SEQN','RIDAGEYR'],'BMX':['SEQN','BMXBMI'],
          'GLU':['SEQN','LBXGLU','WTSAF2YR'],'GHB':['SEQN','LBXGH'],
          'TRIGLY':['SEQN','LBXTLG' if s=='L' else 'LBXTR']}
    frames=[]
    for part,names in cols.items():
        f=pd.read_sas(Path(cache)/f'{part}_{s}.xpt',format='xport')[names]
        if f.SEQN.duplicated().any(): raise ValueError(f'duplicate key: {part}_{s}')
        frames.append(f.rename(columns={'LBXTLG':'LBXTR'}))
    d=frames[0]
    for f in frames[1:]: d=d.merge(f,on='SEQN',how='inner',validate='one_to_one')
    merged=len(d)
    if cycle=='2017-18':
        f=pd.read_sas(Path(cache)/'FASTQX_J.xpt',format='xport')[['SEQN','PHAFSTHR','PHAFSTMN']]
        if f.SEQN.duplicated().any(): raise ValueError('duplicate FASTQX key')
        d=d.merge(f,on='SEQN',how='inner',validate='one_to_one')
        hours=d.PHAFSTHR+d.PHAFSTMN/60
        d=d[(hours>=8)&(hours<24)].drop(columns=['PHAFSTHR','PHAFSTMN'])
    d=d.dropna()
    d=d[(d.RIDAGEYR>=20)&(d.WTSAF2YR>0)&(d.LBXGLU>0)&(d.LBXTR>0)&(d.BMXBMI>0)&(d.LBXGH>0)].sort_values('SEQN')
    if cycle=='2021-23': d=d.assign(LBXTR=-12.19+.9785*d.LBXTR)
    return d, {'cycle':cycle,'joined':merged,'eligible':len(d),'age20_39':int((d.RIDAGEYR<40).sum()),'age40_64':int(((d.RIDAGEYR>=40)&(d.RIDAGEYR<65)).sum()),'age65plus':int((d.RIDAGEYR>=65).sum())}
def quantile(scores,alpha=.1):
    scores=np.asarray(scores); k=math.ceil((scores.size+1)*(1-alpha))
    if k>scores.size: raise ValueError('Insufficient calibration observations')
    return float(np.partition(scores,k-1)[k-1])
def bin_id(x): return np.searchsorted(BINS[1:-1],x,side='right')
def fit(d,seed):
    rng=np.random.default_rng(seed); age=d.RIDAGEYR.to_numpy();fitgroups=[];calgroups=[]
    for mask in (age<40,(age>=40)&(age<65),age>=65):
        idx=rng.permutation(np.flatnonzero(mask));k=int(.8*len(idx));fitgroups.extend(idx[:k]);calgroups.extend(idx[k:])
    fitidx=np.array(fitgroups);calidx=np.array(calgroups)
    x=d[FEATURES].to_numpy(); y=d.LBXGH.to_numpy()
    design=np.column_stack([np.ones(len(x)),x])
    b=np.linalg.lstsq(design[fitidx],y[fitidx],rcond=None)[0]
    scores=np.abs(y[calidx]-design[calidx]@b); group=bin_id(x[calidx,2])
    return b,quantile(scores),np.array([quantile(scores[group==j]) for j in range(3)]),np.bincount(group,minlength=3)
def bounds(obs,eps,level=0.):
    """Nested alpha-cuts, level 0=support and level 1=reported center."""
    if not (0<=eps<1 and 0<=level<=1): raise ValueError('invalid uncertainty')
    return obs+(1-level)*(obs/(1+eps)-obs),obs+(1-level)*(obs/(1-eps)-obs)
def envelope(offset,slope,lo,hi,qs):
    """Exact hull of all piecewise symmetric intervals over feasible glucose.
    Include one-sided limits at bin boundaries (closed hull).
    """
    lower=np.full_like(lo,np.inf,dtype=float); upper=np.full_like(hi,-np.inf,dtype=float)
    for j,q in enumerate(qs):
        l=np.maximum(lo,BINS[j]); h=np.minimum(hi,BINS[j+1])
        ok=(l<=h) & ((l<BINS[j+1]) | (bin_id(l)==j))
        # for the half-open lower bin, a point at its upper boundary alone is excluded
        a=offset+slope*l; z=offset+slope*h
        lower=np.where(ok,np.minimum(lower,np.minimum(a,z)-q),lower)
        upper=np.where(ok,np.maximum(upper,np.maximum(a,z)+q),upper)
    if not np.all(np.isfinite(lower)&np.isfinite(upper)): raise ValueError('invalid envelope')
    return lower,upper
def intervals(offset,slope,obs,qg,qs,eps):
    pred=offset+slope*obs; q=qs[bin_id(obs)]
    lo,hi=bounds(obs,eps)
    p0,p1=np.minimum(offset+slope*lo,offset+slope*hi),np.maximum(offset+slope*lo,offset+slope*hi)
    return {'global':(pred-qg,pred+qg),'glucose_mondrian':(pred-q,pred+q),
            'global_envelope':(p0-qg,p1+qg),'center_bin_envelope':(p0-q,p1+q),
            'partition_envelope':envelope(offset,slope,lo,hi,qs)}
def metrics(y,l,h,w):
    cover=(y>=l)&(y<=h)
    score=h-l+20*np.maximum(l-y,0)+20*np.maximum(y-h,0)
    return cover,h-l,score
def evaluate(d,b,qg,qs,cycle,seed):
    x=d[FEATURES].to_numpy(); y=d.LBXGH.to_numpy(); w=d.WTSAF2YR.to_numpy()
    offset=b[0]+b[1]*x[:,0]+b[2]*x[:,1]+b[4]*x[:,3]; slope=b[3]; g=x[:,2]
    age=x[:,0]; masks=[np.ones(len(y),dtype=bool),age<40,(age>=40)&(age<65),age>=65]
    rows=[]
    for eps in EPS:
        per={m:[] for m in METHODS}
        baseline=intervals(offset,slope,g,qg,qs,0)['glucose_mondrian']
        for direction in (-1,0,1):
            actual_obs=g*(1+direction*eps)
            ints=intervals(offset,slope,actual_obs,qg,qs,eps)
            # all simulated observations must yield a hull containing the clean Mondrian band
            l,h=ints['partition_envelope']
            if not (np.all(l<=baseline[0]+1e-10) and np.all(h>=baseline[1]-1e-10)):
                raise AssertionError('containment violated')
            for m,(l,h) in ints.items(): per[m].append(metrics(y,l,h,w))
        for m,scens in per.items():
            cov=np.stack([a[0] for a in scens]); width=np.stack([a[1] for a in scens]); score=np.stack([a[2] for a in scens])
            simultaneous=cov.all(axis=0)
            for group,mask in zip(GROUPS,masks):
                for weighting in ('unweighted','fasting_weighted'):
                    weights=w[mask] if weighting=='fasting_weighted' else None
                    avg=lambda z: float(np.average(z[...,mask],axis=-1,weights=weights)) if z.ndim==1 else np.average(z[...,mask],axis=-1,weights=weights)
                    cv=avg(cov); wi=avg(width); sc=avg(score)
                    rows.append(dict(seed=seed,cycle=cycle,epsilon=eps,method=m,group=group,weighting=weighting,n=int(mask.sum()),coverage_minus=cv[0],coverage_zero=cv[1],coverage_plus=cv[2],coverage_worst=min(cv),coverage_all3=avg(simultaneous),mean_width=float(wi.mean()),mean_interval_score=float(sc.mean())))
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',default='cache');p.add_argument('--out',default='results');p.add_argument('--splits',type=int,default=200);a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    manifest=download(a.cache); (out/'source_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    frames={}; counts=[]
    for cycle in CYCLES:
        frames[cycle],c=cohort(a.cache,cycle);counts.append(c)
    pd.DataFrame(counts).to_csv(out/'cohorts.csv',index=False)
    source=frames['2017-18']; rows=[]; fits=[]
    for seed in range(20261001,20261001+a.splits):
        b,qg,qs,ns=fit(source,seed)
        fits.append(dict(seed=seed,global_q=qg,q0=qs[0],q1=qs[1],q2=qs[2],n0=ns[0],n1=ns[1],n2=ns[2],glucose_slope=b[3]))
        for cycle in ('2013-14','2015-16','2021-23'):
            rows.extend(evaluate(frames[cycle],b,qg,qs,cycle,seed))
    d=pd.DataFrame(rows)
    cols=['coverage_minus','coverage_zero','coverage_plus','coverage_worst','coverage_all3','mean_width','mean_interval_score']
    keys=['cycle','epsilon','method','group','weighting']
    d.to_csv(out/'split_metrics.csv',index=False)
    d.groupby(keys)[cols].mean().reset_index().to_csv(out/'aggregate.csv',index=False,float_format='%.8f')
    # minimum of age-group simultaneous coverage and subgroup spread, computed within split
    g=d[d.group!='all'].groupby(['seed','cycle','epsilon','method','weighting']).coverage_all3.agg(['min','max']).reset_index()
    g['spread']=g['max']-g['min']
    g.groupby(['cycle','epsilon','method','weighting'])[['min','spread']].agg(['mean',lambda v:v.quantile(.025),lambda v:v.quantile(.975)]).set_axis(['min_mean','min_p025','min_p975','spread_mean','spread_p025','spread_p975'],axis=1).reset_index().to_csv(out/'subgroup.csv',index=False,float_format='%.8f')
    pd.DataFrame(fits).to_csv(out/'calibration_splits.csv',index=False)
    print(pd.DataFrame(counts).to_string(index=False));print('completed',a.splits,'source splits;',len(d),'aggregate split/group rows')
if __name__=='__main__': main()
