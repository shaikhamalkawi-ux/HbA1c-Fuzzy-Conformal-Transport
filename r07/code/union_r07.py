"""R07 incremental exact gap-preserving report sets, using inherited R06 model definitions.
Requires unmodified R06 code on PYTHONPATH, authorized source/Chile raw data via --root.
No participant-level rows leave memory. Float64 declared model semantics (same as R06),
not sklearn float32 inference. Positive glucose, other features fixed.
"""
import argparse, json, math, time, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from experiment_r06 import source_cohort, chile, anchor, Ensemble, FEATURES, existing_hull
from audit_r05 import make_model
from certified_bands_r05 import TreeBand
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

SEEDS = list(range(20261001, 20261101)) # 100 fixed prefix, no selection from target outcomes
MODELS = ['tree_cqr', 'qrf5', 'boost5']
SCENARIOS = ['zero','fixed5','fixed10','III_same90_asym','III_repeat95_asym','Finland90_asym','Finland95_asym']
COLS = ['seed','model','scenario','group','weighting','n','a','b','containment',
        'coverage_union','coverage_hull','coverage_reference','coverage_naive','gap_hit',
        'disconnected_rate','mean_components','mean_union_length','mean_hull_width','mean_gap_length',
        'mean_hull_interval_score','miss_union_given_refmiss_contribution','miss_union_given_refcover_outside_contribution',
        'miss_hull_given_refmiss_contribution','miss_hull_given_refcover_outside_contribution']
_CONTEXT = None

def merge(intervals):
    intervals=list(intervals);assert intervals
    xx=sorted((float(l),float(u)) for l,u in intervals)
    assert all(np.isfinite(x) and np.isfinite(y) and x<=y for x,y in xx)
    out=[list(xx[0])]
    for l,u in xx[1:]:
        if l<=out[-1][1]:
            out[-1][1]=max(out[-1][1],u)
        else:out.append([l,u])
    return np.asarray(out,float)

def partition(cuts):
    cuts=np.unique(np.asarray(cuts,float))
    cuts=cuts[np.isfinite(cuts)&(cuts>0)]
    ans=[]
    edges=np.r_[0.,cuts,np.inf]
    for l,u in zip(edges[:-1],edges[1:]):
        mid=l+(u-l)*.5 if np.isfinite(u) else l+1.
        assert l<mid<u # exact open-cell representative in declared real-valued model
        ans.append((l,u,False,mid))
        if np.isfinite(u): ans.append((u,u,True,u))
    return np.asarray(ans,float)

def active(part,L,U):
    l,u,point=part[:,:3].T
    return np.where(point[None,:].astype(bool),
                    (L[:,None]<=l)&(U[:,None]>=l),
                    (L[:,None]<u)&(U[:,None]>l))

def tree_cuts(params):
    return sorted({100.,126.,*[x for leaf in params[0] for x in (leaf.lo,leaf.hi) if np.isfinite(x) and x>0]})

def tree_clean(params,X):
    b=TreeBand(*params,X)
    l,h=b.evaluate(X[:,2],0)
    return l,h,b.pred

def oracle_tree(params,X,v,a,b):
    """Independent oracle: select directly from open/closed leaf-calibration cells."""
    band=TreeBand(*params,X); L=v/(1+b);U=v/(1-a)
    res=[[] for _ in v]
    for l,u,lc,uc,i,lo,hi in band.cells:
        m=band.z[i]&((U>l)|((U==l)&lc))&((L<u)|((L==u)&uc))
        for idx in np.flatnonzero(m):res[idx].append((lo,hi))
    return [merge(x) for x in res]

def contains_interval(S,lo,hi):
    return bool(np.any((S[:,0]<=lo+1e-9)&(S[:,1]>=hi-1e-9)))

def evaluate_one(seed):
    src,d,radii=_CONTEXT
    X=d[FEATURES].to_numpy(float);g=X[:,2];v=d.alternative.to_numpy(float);y=d.LBXGH.to_numpy(float)
    XP=X.copy();XP[:,2]=v
    w=d.survey_weight.to_numpy(float); assert np.isfinite(w).all() and (w>0).all()
    Amax=max(ab[0] for ab in radii.values());Bmax=max(ab[1] for ab in radii.values())
    rows=[]; chk={'containment':0,'tree_oracle':0,'legacy_hull':0,'gap_identity':0,'zero_equals_naive':0}
    for name in MODELS:
        if name=='tree_cqr':
            model=make_model(src,seed,name)
            cuts=tree_cuts(model)
            clean=lambda x:tree_clean(model,x)
        else:
            model=Ensemble(src,seed,name)
            cuts=model.cuts
            clean=model.clean
        ref_l,ref_h,_=clean(X);alt_l,alt_h,_=clean(XP)
        ref=(ref_l<=y)&(y<=ref_h);naive=(alt_l<=y)&(y<=alt_h)
        part=partition(cuts)
        I,J=np.nonzero(active(part,v/(1+Bmax),v/(1-Amax)))
        XX=XP[I].copy();XX[:,2]=part[J,3]
        ll,hh,_=clean(XX)
        # lookup interval for each case/cell; only maximal feasible support rows populated
        lows=np.full((len(v),len(part)),np.nan);highs=lows.copy()
        lows[I,J]=ll;highs[I,J]=hh
        for key,(a,b) in radii.items():
            mask=active(part,v/(1+b),v/(1-a)); assert np.isfinite(lows[mask]).all()
            unions=[merge(zip(lows[i,m],highs[i,m])) for i,m in enumerate(mask)]
            Hlo=np.asarray([S[0,0] for S in unions]);Hhi=np.asarray([S[-1,1] for S in unions])
            hull_width=Hhi-Hlo;union_length=np.asarray([sum(S[:,1]-S[:,0]) for S in unions])
            gap_length=hull_width-union_length;gap_length[np.abs(gap_length)<1e-12]=0.
            assert np.all(gap_length>=0)
            gap_sum=np.asarray([sum(S[1:,0]-S[:-1,1]) for S in unions])
            np.testing.assert_allclose(gap_length,gap_sum,atol=1e-10,rtol=1e-10);chk['gap_identity']+=len(v)
            covered_union=np.asarray([((S[:,0]<=yy)&(S[:,1]>=yy)).any() for S,yy in zip(unions,y)])
            covered_hull=(Hlo<=y)&(y<=Hhi)
            gap_hit=covered_hull&~covered_union
            assert np.all(covered_union<=covered_hull)
            ncomp=np.asarray([len(S) for S in unions])
            assert np.all((gap_length<=0)|(ncomp>1)) # tiny gaps may round to zero
            # Deterministic set inclusion relative to known reference, not probabilistic guarantee.
            inside=(g>=v/(1+b))&(g<=v/(1-a))
            for i in np.flatnonzero(inside):
                assert contains_interval(unions[i],ref_l[i],ref_h[i]),(name,key,i,seed)
            chk['containment']+=int(inside.sum())
            assert not np.any((ref&inside)&(~covered_union))
            # Exact identity splits actual failure into disjoint mechanisms.
            uu1=(~covered_union)&(~ref);uu2=(~covered_union)&ref&(~inside)
            hh1=(~covered_hull)&(~ref);hh2=(~covered_hull)&ref&(~inside)
            assert np.array_equal(uu1|uu2,~covered_union)
            assert np.array_equal(hh1|hh2,~covered_hull)
            if name=='tree_cqr':
                oracle=oracle_tree(model,X,v,a,b)
                for i,(S,T) in enumerate(zip(unions,oracle)):
                    np.testing.assert_allclose(S,T,atol=1e-10,rtol=1e-10)
                chk['tree_oracle']+=len(v)
            if seed==SEEDS[0]:
                if name=='tree_cqr':old_l,old_h=existing_hull(d,name,model,v,a,b)
                else:old_l,old_h=model.hull(X,v,a,b)
                np.testing.assert_allclose(Hlo,old_l,atol=1e-8,rtol=1e-8)
                np.testing.assert_allclose(Hhi,old_h,atol=1e-8,rtol=1e-8)
                chk['legacy_hull']+=len(v)
            if key=='zero':
                np.testing.assert_allclose(Hlo,alt_l,atol=1e-10);np.testing.assert_allclose(Hhi,alt_h,atol=1e-10)
                assert np.array_equal(covered_union,naive) and np.all(ncomp==1)
                chk['zero_equals_naive']+=len(v)
            hull_score=hull_width+20*np.maximum(Hlo-y,0)+20*np.maximum(y-Hhi,0)
            vals=np.column_stack([inside,covered_union,covered_hull,ref,naive,gap_hit,ncomp>1,ncomp,union_length,
               hull_width,gap_length,hull_score,uu1,uu2,hh1,hh2])
            ag=d.RIDAGEYR.to_numpy()
            for group,gm in [('all',np.ones(len(v),bool)),('20-39',ag<40),('40-64',(ag>=40)&(ag<65)),('65+',ag>=65)]:
                for weighting,ww in [('unweighted',np.ones(len(v))),('selected_survey_weighted',w)]:
                    ww=ww[gm];agg=np.average(vals[gm],weights=ww,axis=0)
                    rows.append((seed,name,key,group,weighting,int(gm.sum()),a,b,*map(float,agg)))
    return rows,chk

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--out',required=True)
    p.add_argument('--workers',type=int,default=4);p.add_argument('--splits',type=int,default=100)
    ar=p.parse_args();root=Path(ar.root);out=Path(ar.out);out.mkdir(exist_ok=True,parents=True)
    assert 1<=ar.splits<=len(SEEDS)
    src=source_cohort(root/'R06_work/J');d=chile(root);d=d[d.alternative.gt(0)].reset_index(drop=True)
    assert len(src)==2219 and len(d)==1179
    rs,summary=anchor(root)
    allr={'zero':(0.,0.),'fixed5':(.05,.05),'fixed10':(.1,.1),**rs}
    radii={k:allr[k] for k in SCENARIOS}
    global _CONTEXT;_CONTEXT=(src,d,radii)
    rows=[]; checks={}; t0=time.time()
    with ProcessPoolExecutor(max_workers=ar.workers,mp_context=mp.get_context('fork')) as pool:
        for i,(rr,cc) in enumerate(pool.map(evaluate_one,SEEDS[:ar.splits]),1):
            rows.extend(rr)
            for k,v in cc.items():checks[k]=checks.get(k,0)+v
            if i in (1,5) or i%10==0:print(i,round(time.time()-t0,1),checks,flush=True)
    df=pd.DataFrame(rows,columns=COLS)
    keys=['model','scenario','group','weighting']
    dfa=df.groupby(keys)[[x for x in COLS if x not in keys+['seed']]].mean().reset_index()
    df.to_csv(out/'union_r07_split_metrics.csv',index=False,float_format='%.10g')
    dfa.to_csv(out/'union_r07_aggregate.csv',index=False,float_format='%.10g')
    # Split dispersion, not independent-sample confidence intervals.
    band=df.groupby(keys)[['mean_gap_length','gap_hit','disconnected_rate','coverage_union','coverage_hull']].quantile([.025,.5,.975]).reset_index().rename(columns={'level_4':'split_quantile'})
    band.to_csv(out/'union_r07_split_dispersion.csv',index=False,float_format='%.10g')
    qa={'source_n':len(src),'chile_paired_n':len(d),'split_count':ar.splits,'seed_start':SEEDS[0],
        'seed_end':SEEDS[ar.splits-1],'models':MODELS,'radii':radii,'aggregate_rows':len(dfa),
        'split_rows':len(df),'checks':checks,'elapsed_seconds':round(time.time()-t0,2),
        'source_files':{f.name:sha(f) for f in (root/'R06_work/J').glob('*.xpt')},
        'chile_file_sha256':sha(next((root/'R06_chile_intake/extracted').glob('*.sav'))),
        'note':'R06-exposed selected Chile outcome cohort; this is a new method comparison, not pristine external sample. Selected-sample weighted sensitivity only. Split dispersion is not population sampling CI.'}
    (out/'union_r07_QA.json').write_text(json.dumps(qa,indent=2)+'\n')
    print(json.dumps(qa,indent=2),flush=True)
if __name__=='__main__': main()
