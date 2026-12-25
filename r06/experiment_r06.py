"""R06 incremental experiment. No individual data exported. Run with project scratch paths via --root.
Models fixed (no hyperparameter selection on targets). Exact hull of explicit finite step functions
at observed report; comparisons to R05 unchanged results are archived separately.
"""
import argparse,io,zipfile,hashlib,json,math,re,time,os
from pathlib import Path
import numpy as np,pandas as pd
from official_audit import source_cohort
from nonlinear_audit import MODELS,fit_model,gbasis,zbasis,source_split
from certified_bands_r05 import fit_tree,fit_gam,TreeBand,AdditiveBand,GAM_KNOTS,gam_g,gam_z,FEATURES
from audit import bin_id,quantile,GROUPS
from audit_r05 import build,make_model,eval_band
from nhanesL_r05 import taylor_domain
from sklearn.ensemble import RandomForestRegressor,GradientBoostingRegressor
import pyreadstat
from scipy.stats import t
MOD=MODELS+['gam_fasting','tree_cqr','qrf5','boost5']
ROOT=None
def read_xpt(p):
 d=pd.read_sas(p,format='xport')
 for c in d.select_dtypes(include='number'):d[c]=d[c].mask(d[c].abs()<1e-60,0)
 assert d.SEQN.is_unique
 return d
def hist(root):
 p=root/'R06_extra_sources'; manifest=json.loads((p/'nhanes_download_manifest.json').read_text())
 for m in manifest:assert hashlib.sha256((p/m['file']).read_bytes()).hexdigest()==m['sha256']
 fs={};designs={};flows={}
 for year in range(2005,2017,2):
  files={f.name.split('_')[0]:read_xpt(f) for f in (p/'nhanes'/str(year)).glob('*.xpt')}
  d=files['DEMO'][['SEQN','RIDAGEYR','RIAGENDR','RIDEXPRG','SDMVSTRA','SDMVPSU']]
  wt=files['GLU'][['SEQN','WTSAF2YR']].merge(files['TRIGLY'][['SEQN','WTSAF2YR']],on='SEQN',validate='one_to_one',suffixes=('_g','_t'))
  assert wt.WTSAF2YR_g.fillna(-1).eq(wt.WTSAF2YR_t.fillna(-1)).all()
  design=d.merge(files['GLU'][['SEQN','WTSAF2YR']],on='SEQN',validate='one_to_one');design=design[design.WTSAF2YR>0]
  cols={'BMX':['BMXBMI'],'GHB':['LBXGH'],'GLU':['LBXGLU','WTSAF2YR'],'TRIGLY':['LBXTR'],'FASTQX':['PHAFSTHR','PHAFSTMN']}
  for k,c in cols.items():d=d.merge(files[k][['SEQN']+c],on='SEQN',validate='one_to_one')
  d['fasting_hours']=d.PHAFSTHR+d.PHAFSTMN/60
  m=(d.RIDAGEYR>=20)&d.RIAGENDR.isin([1,2])&(d[['BMXBMI','LBXGH','LBXGLU','LBXTR','WTSAF2YR']]>0).all(axis=1)&d.PHAFSTMN.between(0,59)&d.fasting_hours.between(8,24,inclusive='left')
  d=d[m].copy().reset_index(drop=True);d.RIDAGEYR=d.RIDAGEYR.clip(upper=80);d['survey_weight']=d.WTSAF2YR
  w=f'US-{year}-{year+1}';fs[w]=d;designs[w]=design
  flows[w]={'n':len(d),'pregnancy_yes':int(d.RIDEXPRG.eq(1).sum()),'strata':int(design.SDMVSTRA.nunique()),'PSUs':len(design[['SDMVSTRA','SDMVPSU']].drop_duplicates()),'weight_frame':len(design),'raw_released_lab_scale':True}
 return fs,designs,flows
def chile(root):
 p=root/'R06_chile_intake';sav=next((p/'extracted').glob('*.sav'))
 assert hashlib.sha256(sav.read_bytes()).hexdigest()=='0ea3e7b9a372c447e74e1e28aef5b8d73a6f20c2cbef435d1150861c76b85acb'
 cols=['IdEncuesta','Edad','Sexo','Glucosa','Hemoglobina_A1C','aux_Hemoglobina_A1C','Trigliceridos','IMC','Horas_ayuno','m3p1','Fexp_F1F2EX2p_Corr','Estrato','Conglomerado']
 d,_=pyreadstat.read_sav(str(sav),usecols=cols);assert d.IdEncuesta.is_unique
 num=pd.to_numeric(d.Hemoglobina_A1C,errors='coerce')
 m=d.Edad.ge(20)&d.Sexo.isin([1,2])&d.Horas_ayuno.between(8,24,inclusive='left')&(d[['Glucosa','aux_Hemoglobina_A1C','Trigliceridos','IMC']]>0).all(axis=1)&num.notna()
 d=d[m].rename(columns={'Edad':'RIDAGEYR','Sexo':'RIAGENDR','Glucosa':'LBXGLU','aux_Hemoglobina_A1C':'LBXGH','Trigliceridos':'LBXTR','IMC':'BMXBMI','Horas_ayuno':'fasting_hours','Fexp_F1F2EX2p_Corr':'survey_weight','m3p1':'alternative'}).copy()
 d.RIDAGEYR=d.RIDAGEYR.clip(upper=80);assert len(d)==1182 and d.alternative.gt(0).sum()==1179
 return d.reset_index(drop=True)
def china(root):
 p=root/'R06_extra_sources/clinical_external_intake/China_BACE2_Mendeley_v3.zip'
 assert hashlib.sha256(p.read_bytes()).hexdigest()=='71aea37e0fa956602a4460388b37b4cabb45264c6c438d95a92812bf347a7841'
 with zipfile.ZipFile(p) as z:d=pd.read_excel(io.BytesIO(z.read(z.namelist()[0])),header=1)
 d.columns=[' '.join(str(c).split()) for c in d.columns]
 def n(c):return pd.to_numeric(d[c],errors='coerce')
 m=d.Gender.isin(['Male','Female'])&n('Age (y)').ge(20)&(pd.concat([n(c) for c in ['FBG (mmol/L)','TG (mmol/L)','HbA1c (%)','BMI (kg/m2)']],axis=1)>0).all(axis=1)
 x=pd.DataFrame({'RIDAGEYR':n('Age (y)').clip(upper=80),'BMXBMI':n('BMI (kg/m2)'),'LBXGLU':n('FBG (mmol/L)')*18.018,'LBXTR':n('TG (mmol/L)')*88.57,'LBXGH':n('HbA1c (%)'),'survey_weight':1.,'case':d['Participant ID'].astype(str).str.startswith('T')})[m].reset_index(drop=True)
 assert len(x)==295
 return x
def anchor(root):
 # Use exact offsets from checked original SAS dictionaries; one first-visit pair per person.
 p=root/'R06_work/iii/nhanes3'; q=json.loads((root/'R06_work/qa/pair_intake_QA.json').read_text())['nhanes3']['parser_columns']
 def parse(stem,fields):
  pos=q[fields];out=[]
  for line in (p/(stem+'.dat')).open():
   val={}
   for k,(a,b) in pos.items():
    s=line[a:b].strip()
    val[k]=float(s) if s and (k in ('SEQN','HSAGEIR','HSAGEU') or s not in ['8'*(b-a),'9'*(b-a)]) else np.nan
   out.append(val)
  return pd.DataFrame(out)
 a=parse('first_lab','first');b=parse('second_lab','second');m=a.HSAGEU.eq(2)&a.HSAGEIR.ge(20)&a.PHPFAST.between(8,24,inclusive='left')&a.G1P.gt(0)&a.SGP.gt(0)
 r=(a.loc[m,'SGP']/a.loc[m,'G1P']-1).to_numpy();assert len(r)==9416
 j=a.merge(b,on='SEQN',validate='one_to_one');eligible=j.HSAGEU.eq(2)&j.HSAGEIR.ge(20)&j.PHPFAST.between(8,24,inclusive='left')&j.PHRFAST.between(8,24,inclusive='left')&j.G1P.gt(0)&j.G1R.gt(0)&j.MXPRDAYS.between(1,52)
 rep=(j.loc[eligible,'G1R']/j.loc[eligible,'G1P']-1).to_numpy();assert len(rep)==734
 fin=pd.read_csv(root/'R06_work/fin/finland/glucose.csv');x=fin[fin.time.eq(0)].pivot(index=['item','cent'],columns='meth',values='y').dropna(subset=['n.plas1','n.plas2']);fr=(x['n.plas2']/x['n.plas1']-1).to_numpy();assert len(fr)==73
 radii={};summary={}
 def qrank(x,lev):
  k=math.ceil((len(x)+1)*lev);return np.sort(x)[k-1] if k<=len(x) else np.inf
 for name,rr in [('III_same',r),('III_repeat',rep),('Finland',fr)]:
  summary[name]={'n':len(rr),'median_signed':float(np.median(rr)),'p95_abs':float(np.quantile(abs(rr),.95))}
  for level in (.90,.95):
   rad=qrank(abs(rr),level);aa=max(0.,qrank(-rr,1-(1-level)/2));bb=max(0.,qrank(rr,1-(1-level)/2))
   radii[name+str(int(level*100))+'_sym']=(float(rad),float(rad));radii[name+str(int(level*100))+'_asym']=(float(aa),float(bb))
 return radii,summary
# All fitted trees interpreted explicitly using real float64 thresholds, not sklearn's float32 input coercion.
def route(tree,X):
 T=tree.tree_;ids=np.zeros(len(X),dtype=int)
 while True:
  nxt=T.children_left[ids];m=nxt>=0
  if not m.any():return ids
  ii=ids[m];ff=T.feature[ii];s=T.threshold[ii]
  ids[m]=np.where(X[m,ff]<=s,T.children_left[ii],T.children_right[ii])
class Ensemble:
 def __init__(self,src,seed,kind,features=FEATURES):
  self.kind=kind;self.features=features;self.gidx=features.index('LBXGLU');fi,ca=source_split(src,seed)
  X=src[features].to_numpy(float);y=src.LBXGH.to_numpy(float)
  if kind=='qrf5':
   self.rf=RandomForestRegressor(n_estimators=12,max_depth=4,min_samples_leaf=40,bootstrap=False,max_features=.8,random_state=seed,n_jobs=1).fit(X[fi],y[fi])
   self.ts=self.rf.estimators_;self.ys=np.unique(y[fi]);self.cdfs=[]
   for tree in self.ts:
    ids=route(tree,X[fi]);b=np.zeros((tree.tree_.node_count,len(self.ys)),dtype=np.float64)
    np.add.at(b,(ids,np.searchsorted(self.ys,y[fi])),1);den=b.sum(axis=1);self.cdfs.append(np.cumsum(b,axis=1)/np.maximum(1,den[:,None]))
  else:
   self.boost=[GradientBoostingRegressor(loss='quantile',alpha=q,n_estimators=30,max_depth=2,min_samples_leaf=40,learning_rate=.08,random_state=seed).fit(X[fi],y[fi]) for q in (.05,.5,.95)]
   self.ts=[tree for m in self.boost for tree in m.estimators_[:,0]]
  self.cuts=np.unique(np.r_[100.,126.,*[tree.tree_.threshold[tree.tree_.feature==self.gidx] for tree in self.ts]])
  v=self.raw(X[ca]);j=bin_id(X[ca,self.gidx]);r=np.maximum(v[:,0]-y[ca],y[ca]-v[:,2]);self.q=np.maximum(0,[quantile(r[j==k]) for k in range(3)])
 def raw(self,X):
  # QRF equal-weight leaf empirical CDFs (no bootstrap; random feature subsets).
  if self.kind=='qrf5':
   out=[]
   for i in range(0,len(X),4096):
    x=X[i:i+4096];cdf=np.zeros((len(x),len(self.ys)))
    for tree,C in zip(self.ts,self.cdfs):cdf+=C[route(tree,x)]
    out.append(np.column_stack([self.ys[np.argmax(cdf>=q*len(self.ts)-1e-10,axis=1)] for q in (.05,.5,.95)]))
   return np.concatenate(out)
  vals=[]
  for m in self.boost:
   p=np.full(len(X),float(m.init_.constant_[0,0]))
   for tree in m.estimators_[:,0]:p+=m.learning_rate*tree.tree_.value[route(tree,X),0,0]
   vals.append(p)
  return np.sort(np.column_stack(vals),axis=1)
 def clean(self,X):
  v=self.raw(X);q=self.q[bin_id(X[:,self.gidx])];return v[:,0]-q,v[:,2]+q,v[:,1]
 def hull(self,X,v,a,b):
  lower=v/(1+b);upper=v/(1-a)
  # Endpoints and both sides of every interior split/calibration cut. Float64 explicit map.
  I=np.arange(len(X));xs=X.copy();xs[:,self.gidx]=lower;l,h,_=self.clean(xs)
  xs[:,self.gidx]=upper;ll,hh,_=self.clean(xs);l=np.minimum(l,ll);h=np.maximum(h,hh)
  for cuts in (self.cuts,np.nextafter(self.cuts,np.inf),np.nextafter(self.cuts,-np.inf)):
   idx,c=np.nonzero((lower[:,None]<=cuts[None,:])&(upper[:,None]>=cuts[None,:]))
   if len(idx):
    xs=X[idx].copy();xs[:,self.gidx]=cuts[c];ll,hh,_=self.clean(xs);np.minimum.at(l,idx,ll);np.maximum.at(h,idx,hh)
  return l,h
def existing_hull(d,model,params,v,a,b):
 band,off,pred=build(d,model,params);v=np.asarray(v,float);L=v/(1+b);U=v/(1-a)
 lo=np.full(len(d),np.inf);hi=np.full(len(d),-np.inf)
 if model=='tree_cqr':
  for l,u,lc,uc,i,lower,upper in band.cells:
   m=band.z[i]&((U>l)|((U==l)&lc))&((L<u)|((L==u)&uc))
   lo=np.where(m,np.minimum(lo,lower),lo);hi=np.where(m,np.maximum(hi,upper),hi)
 else:
  for l,u,lc,uc,j,s,c in band.cells:
   m=((U>l)|((U==l)&lc))&((L<u)|((L==u)&uc))
   aa=np.maximum(L,l);bb=np.minimum(U,u);aa=np.where(m,aa,1.);bb=np.where(m,bb,1.)
   y0=band.h(aa);y1=band.h(bb)
   lo=np.where(m,np.minimum(lo,np.minimum(y0,y1)-band.q[j]),lo);hi=np.where(m,np.maximum(hi,np.maximum(y0,y1)+band.q[j]),hi)
  lo+=off;hi+=off
 assert np.isfinite(lo).all() and np.isfinite(hi).all()
 return lo,hi
def scores(y,l,u,p):
 cv=(y>=l)&(y<=u);w=u-l;s=w+20*np.maximum(l-y,0)+20*np.maximum(y-u,0)
 return np.column_stack([cv,w,s,abs(p-y),(p-y)**2])
CTX=None
def run_seed(seed):
 src,frames,d,china,paired,radii,weights,metas=CTX
 g=d.LBXGLU.to_numpy();y=d.LBXGH.to_numpy();xp=paired[FEATURES].to_numpy(float);gp=xp[:,2];v=paired.alternative.to_numpy();yp=paired.LBXGH.to_numpy();X=d[FEATURES].to_numpy(float)
 res=[];pairrows=[];chrows=[];design={}
 def emit(model,scenario,vals):
  sums=weights@vals;sums[:,4]=np.sqrt(sums[:,4])
  for meta,row in zip(metas,sums):res.append((seed,model,scenario,*meta,*row))
  if scenario in ('clean','5pct_common'):design[(model,scenario)]=vals[:,[0,1,2,3]].astype(np.float32)
 def pe(model,scenario,lower,upper,pred,inside=None,base=None):
  z=scores(yp,lower,upper,pred)
  for group,mask in [('all',np.ones(len(yp),bool)),('20-39',paired.RIDAGEYR.to_numpy()<40),('40-64',paired.RIDAGEYR.between(40,65,inclusive='left').to_numpy()),('65+',paired.RIDAGEYR.to_numpy()>=65)]:
   a=z[mask].mean(axis=0);a[-1]=np.sqrt(a[-1]); pc=float(np.mean(inside[mask])) if inside is not None else np.nan
   fail=float(np.mean(~base[mask])) if base is not None else np.nan
   pairrows.append((seed,model,scenario,group,int(mask.sum()),*a,pc,fail))
 for model in MOD:
  if model in ('qrf5','boost5'):
   m=Ensemble(src,seed,model);l,h,p=m.clean(X);emit(model,'clean',scores(y,l,h,p))
   # Exact report hull at reference for 5% stress, and true paired report for external anchors.
   # Limit exact ensemble evaluation to the new Chile outcome domain (else clean only).
   z=m.clean(xp);na=m.clean(np.column_stack([xp[:,:2],v,xp[:,3:]]));pe(model,'reference',*z);pe(model,'naive_alt',*na)
   for label,(a,b) in radii.items():
    ll,uu=m.hull(xp,v,a,b);inside=(v/gp-1>=-a-1e-12)&(v/gp-1<=b+1e-12);base=(yp>=z[0])&(yp<=z[1])
    assert np.all(ll[inside]<=z[0][inside]+1e-8) and np.all(uu[inside]>=z[1][inside]-1e-8)
    pe(model,label,ll,uu,na[2],inside,base)
  else:
   params=make_model(src,seed,model);band,off,p=build(d,model,params);cl,ch=band.evaluate(g,0);emit(model,'clean',scores(y,cl+off,ch+off,p))
   # Exact continuum on new waves only; common interval width and score explicitly labelled.
   l,h=band.reduce(g,.05,.05);l+=off;h+=off;assert np.all(l<=cl+off+2e-8) and np.all(h>=ch+off-2e-8);emit(model,'5pct_common',scores(y,l,h,p))
   z0,z1=existing_hull(paired,model,params,gp,0.,0.);p0=build(paired,model,params)[2]
   alt=paired.copy();alt.LBXGLU=v;p1=build(alt,model,params)[2];n0,n1=existing_hull(paired,model,params,v,0.,0.)
   pe(model,'reference',z0,z1,p0);pe(model,'naive_alt',n0,n1,p1)
   for label,(a,b) in radii.items():
    ll,uu=existing_hull(paired,model,params,v,a,b);inside=(v/gp-1>=-a-1e-12)&(v/gp-1<=b+1e-12);base=(yp>=z0)&(yp<=z1)
    assert np.all(ll[inside]<=z0[inside]+1e-8) and np.all(uu[inside]>=z1[inside]-1e-8)
    pe(model,label,ll,uu,p1,inside,base)
   if model=='affine_full':
    bnd,o,pp=build(china,model,params);cg=china.LBXGLU.to_numpy();cy=china.LBXGH.to_numpy();l,h=bnd.evaluate(cg,0);l+=o;h+=o
    for s,mask in [('all',np.ones(len(china),bool)),('T2D',china.case.to_numpy()),('NGT',~china.case.to_numpy())]:
     vv=scores(cy,l,h,pp)[mask].mean(axis=0);vv[-1]=vv[-1]**.5;chrows.append((seed,'A4','clean',s,int(mask.sum()),*vv))
    l,h=bnd.reduce(cg,.05,.05)
    vv=scores(cy,l+o,h+o,pp).mean(axis=0);vv[-1]=vv[-1]**.5;chrows.append((seed,'A4','5pct_common','all',len(china),*vv))
 # Reduced models built source-only: tree and ensemble restricted exact four inputs.
 for name in ('qrf5','boost5'):
  m=Ensemble(src,seed,name,FEATURES[:-1]);l,h,p=m.clean(china[FEATURES[:-1]].to_numpy(float));cy=china.LBXGH.to_numpy()
  for s,mask in [('all',np.ones(len(china),bool)),('T2D',china.case.to_numpy()),('NGT',~china.case.to_numpy())]:
   vv=scores(cy,l,h,p)[mask].mean(axis=0);vv[-1]=vv[-1]**.5;chrows.append((seed,name.replace('5','4'),'clean',s,int(mask.sum()),*vv))
 return res,pairrows,chrows,design
def main(root,out,n,workers):
 global CTX;src=source_cohort(root/'R06_work/J');assert len(src)==2219
 frames,designs,flows=hist(root);c=chile(root);frames['Chile-selected']=c;cn=china(root);paired=c[c.alternative.gt(0)].reset_index(drop=True)
 radii,anchor_summary=anchor(root);# predeclared scenario subset across all models, no target outcome selection
 # 5% and 10% are fixed; external primary asymmetric/symmetric 90%; 95% and other regimes secondary.
 radii={'fixed2':(.02,.02),'fixed5':(.05,.05),'fixed10':(.1,.1),**radii}
 # Reduce computational overhead: all six original models all radii; same for new ensembles (actual paired only).
 d=pd.concat([x.assign(wave=w) for w,x in frames.items()],ignore_index=True);weights=[];meta=[]
 for w,f in frames.items():
  a=d.RIDAGEYR.to_numpy();wm=d.wave.eq(w).to_numpy()
  for group,gmask in [('all',np.ones(len(d),bool)),('20-39',a<40),('40-64',(a>=40)&(a<65)),('65+',a>=65),('no_known_pregnancy',~d.RIDEXPRG.eq(1).to_numpy())]:
   if group=='no_known_pregnancy' and w.startswith('Chile'):continue
   for weighting in ('unweighted','weighted'):
    m=wm&gmask;vec=m.astype(float)*(d.survey_weight.to_numpy() if weighting=='weighted' else 1.);weights.append(vec/vec.sum());meta.append((w,group,weighting,int(m.sum())))
 CTX=(src,frames,d,cn,paired,radii,np.array(weights),meta)
 out.mkdir(parents=True,exist_ok=True)
 (out/'cohort_flow.json').write_text(json.dumps({'source_n':len(src),'historical':flows,'Chile':len(c),'Chile_pairs':len(paired),'China_BACE2':len(cn),'records_new_full':len(d),'source_hashes_verified':True,'historical_lab_scales':'as released, no unverified bridge; assay-era heterogeneity sensitivity, not assay equivalence'},indent=2))
 (out/'anchors.json').write_text(json.dumps({'anchor_summary':anchor_summary,'radii':radii,'Chile_pair_containment':{k:float(np.mean((paired.alternative/paired.LBXGLU-1>=-a-1e-12)&(paired.alternative/paired.LBXGLU-1<=b+1e-12))) for k,(a,b) in radii.items()}},indent=2))
 start=time.time();R=[];P=[];C=[];D={}
 # Save every completed seed to recover interruption; no person-level data persisted.
 from concurrent.futures import ProcessPoolExecutor
 import multiprocessing as mp
 seeds=range(20261001,20261001+n)
 def save():
  cols=['coverage','width','interval_score','mae','rmse']
  for name,data,keys in [('transport',R,['seed','model','scenario','wave','group','weighting','n']),('paired',P,['seed','model','scenario','group','n']),('china',C,['seed','model','scenario','group','n'])]:
   tab=pd.DataFrame(data,columns=keys+cols+(['pair_containment','reference_miss'] if name=='paired' else []));tab.to_csv(out/(name+'_splits.csv'),index=False,float_format='%.9g')
   keys2=keys[1:];tab.groupby(keys2,dropna=False).mean(numeric_only=True).drop(columns='seed').reset_index().to_csv(out/(name+'_aggregate.csv'),index=False,float_format='%.9g')
 with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('fork')) as ex:
  for k,(r,p,c,design) in enumerate(ex.map(run_seed,seeds,chunksize=1),1):
   R+=r;P+=p;C+=c
   for key,arr in design.items():
    if key not in D:D[key]=arr.astype(float)
    else:D[key]+=arr
   if k%10==0 or k==1:print(k,'seeds',round(time.time()-start,1),flush=True);save()
 save();rows=[];idx=0
 for w,f in frames.items():
  sl=slice(idx,idx+len(f));idx+=len(f)
  if w not in designs:continue
  for (model,sc),v in D.items():
   for j,met in enumerate(['coverage','width','interval_score','mae']):
    a=v[sl,j]/n;mask=np.ones(len(f),bool);rows.append({'wave':w,'model':model,'scenario':sc,'metric':met,**taylor_domain(f,designs[w],a,mask)})
    if model!='affine_fasting' and ('affine_fasting',sc) in D:
     diff=a-D[('affine_fasting',sc)][sl,j]/n;rows.append({'wave':w,'model':model+'_minus_A5','scenario':sc,'metric':met,**taylor_domain(f,designs[w],diff,mask)})
 pd.DataFrame(rows).to_csv(out/'historical_design.csv',index=False,float_format='%.9g')
 (out/'run_QA.json').write_text(json.dumps({'completed_seeds':n,'new_full_records':len(d),'pair_rows':len(paired),'models':MOD,'fit_source_only':True,'R05_target_results_not_rerun':True,'elapsed_seconds':time.time()-start,'transport_rows':len(R),'paired_rows':len(P),'reduced_rows':len(C),'design_rows':len(rows)},indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--out',required=True);p.add_argument('--splits',type=int,default=200);p.add_argument('--workers',type=int,default=7);a=p.parse_args();main(Path(a.root),Path(a.out),a.splits,a.workers)
