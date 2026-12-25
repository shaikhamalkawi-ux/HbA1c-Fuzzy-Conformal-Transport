"""Only new QRF5/B5 experiments on R05 targets, not a replay of R05 estimators."""
from experiment_r06 import *
from wave2018 import cohort2018
from official_audit import official_cohort
from wave2021 import cohort2021
from nhanesL_r05 import cohortL
CTX2=None
def run(s):
 src,d,W,meta=CTX2;X=d[FEATURES].to_numpy(float);y=d.LBXGH.to_numpy();r=[]
 for model in ('qrf5','boost5'):
  m=Ensemble(src,s,model);l,h,p=m.clean(X);z=W@scores(y,l,h,p);z[:,4]=np.sqrt(z[:,4]);r.extend([(s,model,*k,*v) for k,v in zip(meta,z)])
 return r
def main(root,out):
 global CTX2
 src=source_cohort(root/'R06_work/J');a,_,_=cohort2018(root/'R06_work/mx18');b,_,_=official_cohort(root/'R06_work/mx20');c,_,_=cohort2021(root/'R06_work/mx21/2021');l,_,_=cohortL(root/'R06_work/usL')
 assert [len(x) for x in (a,b,c,l)]==[11911,2120,2139,2808]
 names=['ENSANUT-2018-19','ENSANUT-2020','ENSANUT-2021','NHANES-2021-23'];d=pd.concat([x.assign(wave=w) for x,w in zip([a,b,c,l],names)],ignore_index=True);W=[];meta=[]
 for w in names:
  a=d.RIDAGEYR.to_numpy();ww=d.wave.eq(w).to_numpy()
  for group,mask in [('all',np.ones(len(d),bool)),('20-39',a<40),('40-64',(a>=40)&(a<65)),('65+',a>=65)]:
   m=ww&mask
   for weight in ('unweighted','weighted'):
    v=m.astype(float)*(d.survey_weight.to_numpy() if weight=='weighted' else 1.);W.append(v/v.sum());meta.append((w,group,weight,int(m.sum())))
 CTX2=src,d,np.array(W),meta
 from concurrent.futures import ProcessPoolExecutor
 import multiprocessing as mp
 rows=[]
 with ProcessPoolExecutor(max_workers=3,mp_context=mp.get_context('fork')) as e:
  for n,r in enumerate(e.map(run,range(20261001,20261201)),1):
   rows.extend(r)
   if n%20==0:print(n,flush=True)
 x=pd.DataFrame(rows,columns=['seed','model','wave','group','weighting','n','coverage','width','interval_score','mae','rmse']);x.to_csv(out/'new_ensembles_prior_splits.csv',index=False);x.groupby(['model','wave','group','weighting','n']).mean(numeric_only=True).drop(columns='seed').reset_index().to_csv(out/'new_ensembles_prior_aggregate.csv',index=False)
if __name__=='__main__':
 import sys;main(Path(sys.argv[1]),Path(sys.argv[2]))
