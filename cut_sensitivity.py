"""Additional alpha-cut sensitivity plus failure counts of center-bin containment."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from audit import cohort,fit,FEATURES,bounds,envelope,intervals,metrics
def run(cache,out,splits):
    source=cohort(cache,'2017-18')[0]
    targets={c:cohort(cache,c)[0] for c in ('2013-14','2015-16','2021-23')}
    rows=[]; eps=.05
    for seed in range(20261001,20261001+splits):
        b,qg,qs,_=fit(source,seed)
        for cycle,d in targets.items():
            x=d[FEATURES].to_numpy(); y=d.LBXGH.to_numpy()
            offset=b[0]+b[1]*x[:,0]+b[2]*x[:,1]+b[4]*x[:,3]; slope=b[3]; g=x[:,2]
            clean=intervals(offset,slope,g,qg,qs,0)['glucose_mondrian']
            cfail=[]
            for direction in (-1,0,1):
                obs=g*(1+direction*eps)
                l,h=intervals(offset,slope,obs,qg,qs,eps)['center_bin_envelope']
                cfail.append((l>clean[0]+1e-10)|(h<clean[1]-1e-10))
            for level in (0.,.25,.5,.75,1.):
                cov=[]; widths=[]; scores=[]; contain=[]
                for direction in (-1,0,1):
                    obs=g*(1+direction*eps)
                    lo,hi=bounds(obs,eps,level); l,h=envelope(offset,slope,lo,hi,qs)
                    z=metrics(y,l,h,None);cov.append(z[0]);widths.append(z[1]);scores.append(z[2])
                    contain.append((l<=clean[0]+1e-10)&(h>=clean[1]-1e-10))
                rows.append(dict(seed=seed,cycle=cycle,level=level,coverage_all3=np.mean(np.all(cov,axis=0)),mean_width=np.mean(widths),mean_interval_score=np.mean(scores),clean_band_containment_all3=np.mean(np.all(contain,axis=0)),center_bin_failure_all3=np.mean(np.any(cfail,axis=0))))
    df=pd.DataFrame(rows)
    Path(out).mkdir(exist_ok=True,parents=True)
    df.to_csv(Path(out)/'cut_splits.csv',index=False)
    df.groupby(['cycle','level']).mean(numeric_only=True).drop(columns='seed').reset_index().to_csv(Path(out)/'alpha_cut.csv',index=False,float_format='%.8f')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cache',default='cache');p.add_argument('--out',default='results');p.add_argument('--splits',type=int,default=200);a=p.parse_args();run(a.cache,a.out,a.splits)
