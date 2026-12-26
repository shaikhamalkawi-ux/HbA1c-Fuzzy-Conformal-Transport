"""Factorial synthetic-response experiment (NOT patient data)."""
import argparse, itertools, json, time
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.ensemble import RandomForestRegressor
from union_r07 import merge,partition,active
from experiment_r06 import route
from risk_budget_r07 import rankq
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
def true(g):
    # sharply discontinuous response; nonmonotone through a bridge region
    return 5.0+0.004*(g-100)+np.select([g<105,g<125,g<145],[0.,3.1,1.45],default=3.4)
def one(job):
    seed,sd,nt,dep=job
    rng=np.random.default_rng(12260800+seed)
    g=rng.uniform(70,180,1800);y=true(g)+rng.normal(0,sd,len(g))
    model=RandomForestRegressor(n_estimators=nt,max_depth=dep,min_samples_leaf=12,random_state=seed,n_jobs=1,bootstrap=True).fit(g[:1000,None],y[:1000])
    def pred(x):
        return np.mean([tr.tree_.value[route(tr,np.asarray(x).reshape(-1,1)),0,0] for tr in model.estimators_],axis=0)
    res=abs(y[1000:1400]-pred(g[1000:1400]));gg=g[1400:];yy=y[1400:];noise=rng.uniform(-1,1,len(gg))
    cuts=np.unique([v for tr in model.estimators_ for v,f in zip(tr.tree_.threshold,tr.tree_.feature) if f==0]);part=partition(cuts); pp=pred(part[:,3]);ref=pred(gg)
    rows=[];checks=0
    for lev,rad in itertools.product((.8,.9,.95),(.01,.05,.10,.20)):
        q=rankq(res,lev);v=gg*(1+rad*noise);L=v/(1+rad);U=v/(1-rad);A=active(part,L,U)
        assert np.all((gg>=L-1e-10)&(gg<=U+1e-10))
        union=[merge(zip(pp[ii]-q,pp[ii]+q)) for ii in A]
        uh=np.array([[(s[0,0]<=t<=s[-1,1]),np.any((s[:,0]<=t)&(s[:,1]>=t)),s[-1,1]-s[0,0],np.sum(s[:,1]-s[:,0]),len(s)] for s,t in zip(union,yy)])
        hits=abs(yy-ref)<=q
        assert np.all(uh[:,1]<=uh[:,0]) and not np.any(hits&~uh[:,1].astype(bool))
        assert np.all(uh[:,2]>=uh[:,3]-1e-10)
        assert all(np.any((s[:,0]<=r-q+1e-9)&(s[:,1]>=r+q-1e-9)) for s,r in zip(union,ref))
        checks+=len(gg)
        rows.append([seed,sd,nt,dep,lev,rad,len(gg),len(cuts),q,uh[:,0].mean(),uh[:,1].mean(),hits.mean(),(uh[:,4]>1).mean(),uh[:,2].mean(),uh[:,3].mean(),(uh[:,2]-uh[:,3]).mean(),(uh[:,0]-uh[:,1]).mean()])
    return rows,checks
def activation(p,v):
    # inf |v/x-1| over each cell closure; open cells at the closest boundary
    l,u,point=p[:,:3].T
    near=np.maximum(l,np.minimum(u,v))
    r=np.abs(v/near-1)
    attained=(point.astype(bool)|((v>l)&(v<u)))
    return r,attained
def radius_tests():
    rng=np.random.default_rng(12708);checks=0;nonmono=0
    for it in range(1000):
        cuts=np.sort(rng.uniform(75,160,8));p=partition(cuts);v=rng.uniform(80,150);c=rng.normal(6,1.5,len(p));w=rng.uniform(.05,.7,len(p)); r,eq=activation(p,v)
        gaps=[]
        for t in np.unique(np.r_[0.,.01,.05,.1,.2,.4,r[(r>0)&(r<.8)] + 1e-9]):
            if t>=1:continue
            pred=(r<t)|((r==t)&eq)
            oracle=active(p,np.array([v/(1+t)]),np.array([v/(1-t)]))[0]
            assert np.array_equal(pred,oracle)
            s=merge(zip(c[pred]-w[pred],c[pred]+w[pred]));gaps.append(s[-1,1]-s[0,0]-sum(s[:,1]-s[:,0]));checks+=1
        nonmono+=int(np.any(np.diff(gaps)<-1e-8) and np.any(np.diff(gaps)>1e-8))
    return checks,nonmono
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--reps',type=int,default=10);a=p.parse_args()
    out=Path(a.out);out.mkdir(exist_ok=True,parents=True);jobs=list(itertools.product(range(a.reps),(.15,.6),(1,8,24),(1,3,6)));rows=[];checks=0;t=time.time()
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=get_context('fork')) as ex:
        for k,(r,c) in enumerate(ex.map(one,jobs,chunksize=1),1):
            rows+=r;checks+=c
            if k%20==0 or k==1:print(k,len(jobs),round(time.time()-t,1),flush=True)
    fields=['replicate','noise_sd','trees','depth','level','radius','n','cuts','q','coverage_hull','coverage_union','coverage_reference','disconnected','hull_width','union_length','gap_length','gap_hit']
    d=pd.DataFrame(rows,columns=fields);d.to_csv(out/'r08_simulation_replicates.csv',index=False)
    d.groupby(fields[1:7]).agg(**{c:(c,'mean') for c in fields[7:]},replicates=('replicate','size')).reset_index().to_csv(out/'r08_simulation_aggregate.csv',index=False)
    nc,nonmono=radius_tests();qa={'regimes':len(d),'synthetic_case_evaluations':checks,'radius_activation_checks':nc,'nonmonotonic_gap_trajectories_of_1000':nonmono,'no_patient_data':True,'elapsed_s':time.time()-t}
    (out/'r08_simulation_QA.json').write_text(json.dumps(qa,indent=2));print(qa,flush=True)
if __name__=='__main__':main()
