"""Independent DiabHealth transport using only the age/glucose features available.
Measured HbA1c, one glucose report; radius scenarios are not paired assay validation."""
import sys,io,zipfile,hashlib,json
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.tree import DecisionTreeRegressor
from types import SimpleNamespace
from risk_budget_r07 import source_cohort,split,rankq
from decision_r10 import *
def main():
 root=Path(sys.argv[1]);out=Path(sys.argv[2])
 with zipfile.ZipFile(root/'independent/diabhealth.zip') as z:b=z.read(z.namelist()[0])
 sha=hashlib.sha256(b).hexdigest();assert sha=='a97c7ff9d94521f37d3b75afa03048c5b1d7cc3dadc0c5fc7c496cdeff236a04'
 d=pd.read_csv(io.BytesIO(b));assert len(d)==604
 valid=d.Age.between(20,85)&d.ScreenGlucose.lt(7)&d.ScreenGlucose.gt(0)&d.HbA1c.gt(0)
 src=source_cohort(root/'R06_work/J');X=src[['RIDAGEYR','LBXGLU']].to_numpy();Y=src.LBXGH.to_numpy()
 rows=[]
 for seed in range(20261001,20261041):
    fi,ti,ci=split(src,seed)
    for model in ('age_glucose_affine','age_glucose_tree'):
      if model.endswith('affine'):
        bx=lambda x:np.column_stack([np.ones(len(x)),(x[:,0]-50)/20,x[:,1]/100])
        co=np.linalg.lstsq(bx(X[fi]),Y[fi],rcond=None)[0];predict=lambda x:bx(x)@co
      else:
        tr=DecisionTreeRegressor(max_depth=5,min_samples_leaf=40,random_state=seed).fit(X[fi],Y[fi]);predict=tr.predict
      for level in [.8,.9,.95]:
        q=rankq(abs(Y[ci]-predict(X[ci])),level)
        for cohort,p in [('all_604',d),('metadata_aligned',d[valid])]:
          age=p.Age.clip(upper=80).to_numpy();v=p.ScreenGlucose.to_numpy()*18.018;y=p.HbA1c.to_numpy()
          if model.endswith('tree'):
            cuts=np.sort(np.unique(tr.tree_.threshold[tr.tree_.feature==1]));l=np.r_[0,cuts];u=np.r_[cuts,np.inf]
            # Evaluate every glucose cell, with fixed observed age; exact leaf semantics, equality left.
            bandcells=[]
            for j,(a,b) in enumerate(zip(l,u)):
              mid=(a+b)/2 if np.isfinite(b) else a+1
              pred=predict(np.column_stack([age,np.full(len(age),mid)]))
              # group distinct output values to keep per-cell eligibility mask
              for val in np.unique(pred):bandcells.append((a,b,False,np.isfinite(b),len(bandcells),val-q,val+q,pred==val))
            band=SimpleNamespace(cells=[x[:7] for x in bandcells],z=np.asarray([x[7] for x in bandcells]))
          for r in [0,.0436,.05,.10,.20]:
            if model.endswith('tree'):res=tree_image(band,v,r,r,y)
            else:
              p1=predict(np.column_stack([age,v/(1+r)]));p2=predict(np.column_stack([age,v/(1-r)]));lo=np.minimum(p1,p2)-q;hi=np.maximum(p1,p2)+q;m=mask_interval(lo,hi);res=(m,m,(y>=lo)&(y<=hi),lo,hi)
            rows.append(dict(seed=seed,cohort=cohort,n=len(p),model=model,level=level,radius=r,**metrics(y,*res)))
 r=pd.DataFrame(rows);r.to_csv(out/'r10_diabhealth_splits.csv',index=False);keys=['cohort','n','model','level','radius'];r.groupby(keys).agg(**{c:(c,'mean') for c in r.columns if c not in keys+['seed']},seeds=('seed','size')).reset_index().to_csv(out/'r10_diabhealth_aggregate.csv',index=False)
 qa=dict(source_doi='10.17632/x8z62gkhhw.1',sha256=sha,n_all=len(d),n_metadata_aligned=int(valid.sum()),age_over85=int((d.Age>85).sum()),glucose_ge7=int((d.ScreenGlucose>=7).sum()),metadata_violation_union=int((~valid).sum()),license='CC BY 4.0',seeds=40,rows=len(r),paired_reports=False,source_training_n=len(src),scope='independent reduced-feature transport; age topcoded 80 as training; no target tuning; known-diabetes exclusion cannot be checked from provided columns; full and restricted overlap')
 (out/'r10_diabhealth_QA.json').write_text(json.dumps(qa,indent=2));print(qa);print(pd.read_csv(out/'r10_diabhealth_aggregate.csv').query('level==.9 and radius in [0,.05,.1]').to_string(index=False))
if __name__=='__main__':main()
