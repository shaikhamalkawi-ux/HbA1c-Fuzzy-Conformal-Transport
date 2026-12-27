"""Reproduce two worked examples from frozen R12 evidence, not a new experiment."""
from pathlib import Path
import sys,json,math
import numpy as np
import pandas as pd
from sklearn.tree import DecisionTreeRegressor
from types import SimpleNamespace
from epa_r10 import rank
from decision_r10 import tree_image,metrics
root=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1])
sources={}
for i in [1,3,5]:
    d=pd.read_csv(root/'independent_epa'/f'PA0{i}_durango_pm25pm10.csv')
    a=d.groupby(pd.to_datetime(d.datetime).dt.floor('h')).PM25a_ATM.agg(['mean','count'])
    sources[i]=a['mean'].where(a['count']>=30).rename(f'PA{i}')
r=pd.read_csv(root/'independent_epa'/'ref-met_durango_may.csv');r.index=pd.to_datetime(r.Date)
d=pd.concat([*sources.values(),r.PM25.rename('y')],axis=1).dropna().sort_index();d=d[(d>0).all(axis=1)]
ix=np.array_split(np.arange(len(d)),5)
fit,score,anchor,test=[d.iloc[i] for i in (np.r_[ix[0],ix[1]],ix[2],ix[3],ix[4])]
assert [len(x) for x in (fit,score,anchor,test)]==[246,123,122,122]
model=DecisionTreeRegressor(max_depth=3,min_samples_leaf=18,random_state=20261227).fit(fit[['PA1']].to_numpy(),fit.y)
cuts=np.sort(model.tree_.threshold[model.tree_.feature==0]);l=np.r_[0,cuts];u=np.r_[cuts,np.inf]
med=model.predict(np.where(np.isfinite(u),(l+np.minimum(u,1e6))/2,l+1).reshape(-1,1))
q0=float(rank(abs(score.y-model.predict(score[['PA1']].to_numpy())),.9))
q=float(rank(abs(score.y-model.predict(score[['PA1']].to_numpy())),.95));rad=float(rank(abs(anchor.PA3/anchor.PA1-1),.95))
def band(h):
    return SimpleNamespace(cells=[(a,b,False,np.isfinite(b),j,p-h,p+h) for j,(a,b,p) in enumerate(zip(l,u,med))],z=np.ones((len(l),len(test)),bool))
frozen=pd.read_csv(root/'results/r10_epa_results.csv')
check=[]
for col in ['PA3','PA5']:
    v=test[col].to_numpy();g=test.PA1.to_numpy();y=test.y.to_numpy()
    for method,radius,bb in [('reference',0,band(q0)),('naive',0,band(q0)),('fixed_split_risk',rad,band(q))]:
        z=tree_image(bb,g if method=='reference' else v,radius,radius,y,(5.,10.))
        obs=metrics(y,*z,t=(5.,10.))
        row=frozen[(frozen.level==.9)&(frozen.report==col)&(frozen.method==method)].iloc[0]
        for key,val in obs.items():
            if key in row and np.isscalar(val):
                assert np.isclose(val,row[key],atol=1e-10,equal_nan=True),(col,method,key,val,row[key])
                check.append((col,method,key))
# Select first held-out chronological hour before inspecting outcome.
obs=test.iloc[0];v=float(obs.PA3);g=float(obs.PA1);y=float(obs.y);L=v/(1+rad);U=v/(1-rad)
cells=[dict(lo=float(a),hi=float(b) if np.isfinite(b) else None,prediction=float(p),lower=float(p-q),upper=float(p+q)) for a,b,p in zip(l,u,med)]
active=[c for c in cells if U>c['lo'] and (c['hi'] is None or L<=c['hi'])]
union=[]
for a,b in sorted((c['lower'],c['upper']) for c in active):
    if union and a<=union[-1][1]:union[-1][1]=max(union[-1][1],b)
    else:union.append([a,b])
z=tree_image(band(q),test.PA3.to_numpy(),rad,rad,test.y.to_numpy(),(5.,10.))
assert np.isclose(union[0][0],z[3][0]) and np.isclose(union[-1][1],z[4][0])
assert any(a<=y<=b for a,b in union)==bool(z[2][0])
a0=pd.read_csv(root/'results/r11_decision_aggregate.csv')
c=a0[(a0.cohort=='NHANES III')&(a0.level==.9)&(a0.a==.0436)&(a0.b==.0436)]
cl={}
for name in ['affine_fasting_certificate','logistic_matched_affine_fasting']:
    row=c[c.method==name].iloc[0];n,i,w,s=(int(row[k]) for k in ('n','issued','wrong','seeds'))
    assert n==733*40 and s==40
    assert np.isclose(i/n,row.yield_rate) and np.isclose(w/i,row.conditional_wrong) and np.isclose(w/n,row.joint_wrong)
    cl[name]=dict(n=n,issued=i,wrong=w,withheld=n-i,correct=i-w,yield_rate=i/n,wrong_per_issued=w/i,wrong_per_all=w/n)
out=dict(clinical=dict(cohort='NHANES III',actual_pairs=733,splits=40,nominal=.9,a=.0436,b=.0436,methods=cl,scope='Actual aggregate repeated-fit results; no individual participant records.'),epa=dict(source_doi='10.23719/1531904',hour=str(test.index[0]),selection='First chronological held-out hour, before inspecting outcome',reference=g,alternative=v,outcome=y,radius=rad,q0=q0,q=q,feasible=[L,U],cells=cells,active_cells=[cells.index(c)+1 for c in active],prediction_union=union,mask=int(z[0][0]),reference_contained=L<=g<=U,outcome_contained=bool(z[2][0]),thresholds=[5,10],native_scale=True),replay_checks=len(check))
(root/'results/practical_examples_r13.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps(out,indent=2))
