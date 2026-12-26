"""Independent environmental audit: hourly collocated sensor measurements.
Chronological split; empirical results only (no exchangeability claim)."""
import sys,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.tree import DecisionTreeRegressor
from types import SimpleNamespace
from decision_r10 import *
from math import ceil

def rank(x,lev):
 k=ceil((len(x)+1)*lev);return np.sort(x)[k-1] if k<=len(x) else np.inf
def main():
 root=Path(sys.argv[1]);out=Path(sys.argv[2]);source={}
 for i in [1,3,5]:
    f=root/f'PA0{i}_durango_pm25pm10.csv';d=pd.read_csv(f)
    a=d.groupby(pd.to_datetime(d.datetime).dt.floor('h')).PM25a_ATM.agg(['mean','count'])
    source[str(i)]=a['mean'].where(a['count']>=30).rename(f'PA{i}')
 r=pd.read_csv(root/'ref-met_durango_may.csv');r.index=pd.to_datetime(r.Date)
 d=pd.concat([*source.values(),r.PM25.rename('y')],axis=1).dropna().sort_index()
 d=d[(d>0).all(axis=1)]
 ix=np.array_split(np.arange(len(d)),5);fit_i=np.r_[ix[0],ix[1]];sc,an,te=ix[2:]
 fitd,score,anchor,test=[d.iloc[i] for i in (fit_i,sc,an,te)]
 model=DecisionTreeRegressor(max_depth=3,min_samples_leaf=18,random_state=20261227).fit(fitd[['PA1']].to_numpy(),fitd.y)
 cuts=np.sort(model.tree_.threshold[model.tree_.feature==0]);l=np.r_[0,cuts];u=np.r_[cuts,np.inf]
 med=model.predict(np.where(np.isfinite(u),(l+np.minimum(u,1e6))/2,l+1).reshape(-1,1))
 pred=lambda dd,field:model.predict(dd[[field]].to_numpy())
 y=test.y.to_numpy();t=(5.,10.)
 rows=[];sweep=[];checks=0
 for lev in (.8,.9,.95):
    q0=rank(abs(score.y-pred(score,'PA1')),lev);q=rank(abs(score.y-pred(score,'PA1')),1-(1-lev)/2)
    rad=rank(abs(anchor.PA3/anchor.PA1-1),1-(1-lev)/2)
    def band(q):
        return SimpleNamespace(cells=[(a,b,False,np.isfinite(b),j,p-q,p+q) for j,(a,b,p) in enumerate(zip(l,u,med))],z=np.ones((len(l),len(test)),bool))
    for col in ['PA3','PA5']:
        v=test[col].to_numpy();g=test.PA1.to_numpy()
        for method,rr,bb in [('reference',0,band(q0)),('naive',0,band(q0)),('fixed_split_risk',rad,band(q))]:
            if rr>=1 or not np.isfinite(rr):
                rows.append(dict(level=lev,report=col,method=method,radius=rr,n=len(test),finite_issued=0.0));continue
            res=tree_image(bb,g if method=='reference' else v,rr,rr,y,t)
            ref=tree_image(bb,g,0,0,y,t);inside=(g>=v/(1+rr))&(g<=v/(1-rr))
            assert not np.any(inside&ref[2]&~res[2]) or method=='reference'
            rows.append(dict(level=lev,report=col,method=method,radius=rr,n=len(test),finite_issued=1.0,pair_containment=(inside.mean() if method!="reference" else np.nan),**metrics(y,*res,t=t)))
        if lev in (.8,.9):
            bb=band(q0);base,crit,att=tree_critical(bb,v,t);eligible=singleton(base)
            for rr in (0,.025,.0436,.05,.1,.15,.2,.4,.6,.8):
                res=tree_image(bb,v,rr,rr,y,t);expected=eligible&((rr<crit)|((rr==crit)&~att));away=np.abs(crit-rr)>1e-10
                assert np.array_equal(singleton(res[0])[away],expected[away]);checks+=away.sum()
                sweep.append(dict(report=col,level=lev,radius=rr,n=len(test),**metrics(y,*res,t=t)))
 qa={'source_doi':'10.23719/1531904','matched_positive_hours':len(d),'split_counts':[len(fitd),len(score),len(anchor),len(test)],'split_dates':[[str(x.index.min()),str(x.index.max())] for x in (fitd,score,anchor,test)],'data_hashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in root.glob('*.csv')},'min_sensor_records_per_hour':30,'critical_checks':int(checks),'thresholds':[5,10],'unit_note':'Native repository concentration scale; no regulatory interpretation; dictionary labels ppm, article uses mass concentration. No unit conversion performed.','temporal_exchangeability_assumed':False,'PA5_role':'untuned alternate sensor; same heldout hours, not independent subjects'}
 (out/'r10_epa_QA.json').write_text(json.dumps(qa,indent=2));pd.DataFrame(rows).to_csv(out/'r10_epa_results.csv',index=False);pd.DataFrame(sweep).to_csv(out/'r10_epa_radius.csv',index=False)
 print(qa);print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':main()
