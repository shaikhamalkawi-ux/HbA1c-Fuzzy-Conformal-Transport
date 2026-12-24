"""R02: independent ENSANUT processed-biomarker transport, common-feature model.
No participant data exported. Full R01 results are preserved separately.
"""
import argparse, hashlib, json, math, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from audit import cohort, fit, quantile, bin_id, intervals, envelope, bounds, BINS, EPS, METHODS, GROUPS, metrics
from download_data import CYCLES, download

# Published source Git blob hash (verified against bytes), not a mutable branch download.
SOURCE_ROOT="https://raw.githubusercontent.com/Z3Pineda/ensanut-explorer/f4c2946415056087ca1b85e9ebf6a9e847fc9071/docs/data/bio"
BLOBS={2020:"b3cfe54dac50be079163858d9db6596631c467f7",2023:"80ac6d47111ceb229922878710e44fbae73cb33c"}
SHA256={2020:"bdcc48aa8a4d07eaa2b40f1756379e242468c506886b4db607c4887e0fdd080e",2023:"ac530e6328ad9ef7e2c659134a59293d4dba821e90365d0e8dac907ef9041338"}
FEATURES=["RIDAGEYR","LBXGLU","LBXTR"]

def load_mexico(cache, year=2020):
    p=Path(cache)/f"ensanut_bio_{year}.csv"
    url=f"{SOURCE_ROOT}/{year}/data.csv"
    if not p.exists():
        p.parent.mkdir(parents=True,exist_ok=True)
        urllib.request.urlretrieve(url,p)
    raw=p.read_bytes()
    blob=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    if blob!=BLOBS[year] or hashlib.sha256(raw).hexdigest()!=SHA256[year]:
        raise ValueError("ENSANUT source fingerprint changed")
    d=pd.read_csv(p,dtype=str)
    if d.ID.isna().any() or d.ID.duplicated().any(): raise ValueError("invalid source identifier")
    hc='HB1AC.Valor' if year==2020 else 'HB1AC'
    cols={'Edad':'RIDAGEYR','Glucosa':'LBXGLU', 'Trigliceridos':'LBXTR', hc:'LBXGH'}
    x=d[list(cols)].apply(lambda s:pd.to_numeric(s.str.replace(',','.',regex=False),errors='coerce')).rename(columns=cols)
    m={"year":year,"url":url,"git_blob_sha1":blob,"sha256":hashlib.sha256(raw).hexdigest(),
       "bytes":len(raw),"raw_rows":len(d),"duplicate_id":int(d.ID.duplicated().sum()),
       "nonnumeric_or_missing":{k:int(v) for k,v in x.isna().sum().items()},
       "age_min":float(x.RIDAGEYR.min()),"age_max":float(x.RIDAGEYR.max())}
    if (x.RIDAGEYR>=20).sum()==0:
        m.update(status="REJECTED",reason="Released Edad field only 1/2, incompatible with adult age in years")
        return None,m
    x=x.dropna()
    x=x[(x.RIDAGEYR>=20)&(x.LBXGLU>0)&(x.LBXTR>0)&(x.LBXGH>0)].copy()
    m.update(status="ACCEPTED",eligible=int(len(x)),excluded=int(len(d)-len(x)),
             age_topcoded=int((x.RIDAGEYR>80).sum()),
             age_groups=[int((x.RIDAGEYR<40).sum()),int(((x.RIDAGEYR>=40)&(x.RIDAGEYR<65)).sum()),int((x.RIDAGEYR>=65).sum())])
    x.RIDAGEYR=x.RIDAGEYR.clip(upper=80)
    return x.reset_index(drop=True),m

def common_fit(d,seed):
    rng=np.random.default_rng(seed); age=d.RIDAGEYR.to_numpy()
    fi=[];ca=[]
    for mask in (age<40,(age>=40)&(age<65),age>=65):
        idx=rng.permutation(np.flatnonzero(mask)); k=int(.8*len(idx))
        fi.extend(idx[:k]);ca.extend(idx[k:])
    x=d[FEATURES].to_numpy();y=d.LBXGH.to_numpy()
    A=np.column_stack([np.ones(len(x)),x])
    b=np.linalg.lstsq(A[fi],y[fi],rcond=None)[0]
    r=np.abs(y[ca]-A[ca]@b); j=bin_id(x[ca,1])
    return b,quantile(r),np.array([quantile(r[j==i]) for i in range(3)])

def snap(x):
    # Only correct round-off on explicitly constructed event surfaces, not measured values.
    out=np.asarray(x).copy()
    for t in BINS[1:-1]: out=np.where(np.abs(out-t)<=1e-11,t,out)
    return out

def exact_at(offset,slope,x,qg,qs,eps,mid=None):
    """At an event or one-sided limiting point. mid fixes the open segment regime."""
    lo=snap(x/(1+eps));hi=snap(x/(1-eps))
    pred=offset+slope*x
    q=qs[bin_id(snap(x) if mid is None else mid)]
    p0,p1=np.minimum(offset+slope*lo,offset+slope*hi),np.maximum(offset+slope*lo,offset+slope*hi)
    if mid is None:
        l,h=envelope(offset,slope,lo,hi,qs)
    else:
        ml=mid/(1+eps);mh=mid/(1-eps)
        l=np.full_like(x,np.inf);h=np.full_like(x,-np.inf)
        for j,r in enumerate(qs):
            a=np.maximum(lo,BINS[j]);c=np.minimum(hi,BINS[j+1]);active=(ml<BINS[j+1])&(mh>=BINS[j])
            v=offset+slope*a;w=offset+slope*c
            l=np.where(active,np.minimum(l,np.minimum(v,w)-r),l)
            h=np.where(active,np.maximum(h,np.maximum(v,w)+r),h)
    return {"global":(pred-qg,pred+qg),"glucose_mondrian":(pred-q,pred+q),
            "global_envelope":(p0-qg,p1+qg),"center_bin_envelope":(p0-q,p1+q),
            "partition_envelope":(l,h)}

def continuum(offset,slope,g,qg,qs,eps):
    """Intersection over every reported x in [g(1-eps),g(1+eps)].
    Event list covers center-bin and both support-boundary crossings.
    Evaluate exact events and both adjacent limiting regimes, relying on monotonicity
    of each endpoint on a fixed regime. Returns (sup lower, inf upper).
    """
    a=g*(1-eps); b=g*(1+eps)
    ev=[a,b]
    for t in BINS[1:-1]:
        for c in (t,t*(1-eps),t*(1+eps)):
            ev.append(np.clip(np.full_like(g,c),a,b))
    ev=np.sort(np.stack(ev,axis=0),axis=0)
    lower={m:np.full_like(g,-np.inf) for m in METHODS}
    upper={m:np.full_like(g,np.inf) for m in METHODS}
    def add(x,mid=None,active=None):
        z=exact_at(offset,slope,x,qg,qs,eps,mid)
        for m,(l,h) in z.items():
            if active is not None:
                l=np.where(active,l,-np.inf);h=np.where(active,h,np.inf)
            lower[m]=np.maximum(lower[m],l);upper[m]=np.minimum(upper[m],h)
    for k in range(ev.shape[0]): add(ev[k])
    for k in range(ev.shape[0]-1):
        l,h=ev[k],ev[k+1]; active=h>l
        if active.any():
            mid=l+(h-l)/2
            add(l,mid,active);add(h,mid,active)
    return {m:(lower[m],upper[m]) for m in METHODS}

def eval_case(d,b,qg,qs,cycle,seed):
    x=d[FEATURES].to_numpy(); y=d.LBXGH.to_numpy()
    age,g,tg=x.T;offset=b[0]+b[1]*age+b[3]*tg;slope=b[2]
    masks=[np.ones(len(y),bool),age<40,(age>=40)&(age<65),age>=65]
    ref=intervals(offset,slope,g,qg,qs,0)['glucose_mondrian']
    rows=[];checks=0
    for eps in EPS:
        per={m:[] for m in METHODS};fail=np.zeros(len(g),bool)
        for direction in (-1,0,1):
            obs=g*(1+direction*eps)
            z=intervals(offset,slope,obs,qg,qs,eps)
            l,h=z['partition_envelope']
            if not (np.all(l<=ref[0]+1e-9) and np.all(h>=ref[1]-1e-9)): raise AssertionError("three-scenario containment")
            checks+=len(g)
            l,h=z['center_bin_envelope']
            fail|=(l>ref[0]+1e-9)|(h<ref[1]-1e-9)
            for m,(l,h) in z.items(): per[m].append(metrics(y,l,h,None))
        co=continuum(offset,slope,g,qg,qs,eps)
        l,h=co['partition_envelope']
        if not (np.all(l<=ref[0]+1e-9) and np.all(h>=ref[1]-1e-9)): raise AssertionError("continuous containment")
        checks+=len(g)
        for m,scens in per.items():
            cov=np.stack([r[0] for r in scens]);width=np.stack([r[1] for r in scens]);score=np.stack([r[2] for r in scens])
            l,h=co[m];cc=(y>=l)&(y<=h); all3=cov.all(axis=0)
            if np.any(cc&~all3 & (np.abs(y-l)>1e-9)&(np.abs(y-h)>1e-9)): raise AssertionError("continuum exceeds scenarios")
            for group,mask in zip(GROUPS,masks):
                cv=cov[:,mask].mean(axis=1)
                rows.append(dict(seed=seed,cycle=cycle,epsilon=eps,method=m,group=group,weighting="unweighted",n=int(mask.sum()),
                    coverage_minus=cv[0],coverage_zero=cv[1],coverage_plus=cv[2],coverage_worst=min(cv),
                    coverage_all3=float(all3[mask].mean()),coverage_continuum=float(cc[mask].mean()),
                    mean_width=float(width[:,mask].mean()),mean_interval_score=float(score[:,mask].mean()),
                    center_failure_all3=float(fail[mask].mean()),continuum_empty=float((l[mask]>h[mask]).mean())))
    return rows,checks

def run():
    p=argparse.ArgumentParser();p.add_argument('--nhanes-cache',default='cache');p.add_argument('--external-cache',default='cache');p.add_argument('--out',default='results_r02');p.add_argument('--splits',type=int,default=200);a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    if not all((Path(a.nhanes_cache)/f"DEMO_{s}.xpt").exists() for _,s in CYCLES.values()): download(a.nhanes_cache)
    frames={}
    for c in CYCLES: frames[c],_=cohort(a.nhanes_cache,c)
    mex,m=load_mexico(a.external_cache,2020)
    _,reject=load_mexico(a.external_cache,2023)
    if mex is None or reject["status"]!="REJECTED": raise AssertionError("source contract")
    frames["ENSANUT-2020"]=mex
    (out/'external_manifest.json').write_text(json.dumps([m,reject],indent=2)+'\n')
    rows=[];checks=0
    for seed in range(20261001,20261001+a.splits):
        params=common_fit(frames["2017-18"],seed)
        for cyc in ('2013-14','2015-16','2021-23','ENSANUT-2020'):
            r,c=eval_case(frames[cyc],*params,cyc,seed);rows.extend(r);checks+=c
        if (seed-20261000)%20==0:print("completed",seed-20261000,flush=True)
    d=pd.DataFrame(rows); cols=['coverage_minus','coverage_zero','coverage_plus','coverage_worst','coverage_all3','coverage_continuum','mean_width','mean_interval_score','center_failure_all3','continuum_empty']
    keys=['cycle','epsilon','method','group','weighting']
    d.to_csv(out/'common_split_metrics.csv',index=False)
    d.groupby(keys)[cols].mean().reset_index().to_csv(out/'common_aggregate.csv',index=False,float_format='%.9f')
    gs=d[d.group!='all'].groupby(['seed','cycle','epsilon','method'])[['coverage_all3','coverage_continuum']].min().reset_index()
    gs.groupby(['cycle','epsilon','method'])[['coverage_all3','coverage_continuum']].agg(['mean',lambda v:v.quantile(.025),lambda v:v.quantile(.975)]).set_axis(['min_all3_mean','min_all3_p025','min_all3_p975','min_cont_mean','min_cont_p025','min_cont_p975'],axis=1).reset_index().to_csv(out/'common_subgroup.csv',index=False,float_format='%.9f')
    (out/'r02_checks.json').write_text(json.dumps({"source_splits":a.splits,"record_scenario_and_continuum_containment_checks":checks,"split_metric_rows":len(d),"external_eligible":len(mex)},indent=2)+'\n')
    print("verified",checks,"containment checks; entries",len(d),flush=True)
if __name__=='__main__':run()
