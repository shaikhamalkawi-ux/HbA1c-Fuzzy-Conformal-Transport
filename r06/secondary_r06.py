"""Secondary and reduced panels; never treat aggregate windows as exam records."""
from experiment_r06 import *
from xml.etree import ElementTree as ET
def mx_support(root,src):
 rows=[]
 for year in ('2023','2024','2025'):
  files=list((root/'R06_work/mx/ensanut'/year).glob('*.csv.zip'))
  def read(p):
   with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(z.namelist()[0]),dtype=str,encoding='latin1',low_memory=False)
  g=read(next(p for p in files if 'GLUCOSA' in p.name));a=read(next(p for p in files if p.name.startswith('antro')))
  key=['FOLIO_I','FOLIO_INT'];g=g.dropna(subset=key);a=a.dropna(subset=key)
  g=g[~g.duplicated(key,keep=False)];a=a[~a.duplicated(key,keep=False)]
  d=g.merge(a[key+['imc','h0302','h0303']],on=key,validate='one_to_one',suffixes=('','_a'))
  def n(k):return pd.to_numeric(d[k],errors='coerce')
  ok=n('h0303').eq(n('h0303_a'))&n('h0302').eq(n('h0302_a'))&n('h0303').ge(20)&n('h0302').isin([1,2])&n('san04').between(8,24,inclusive='left')&n('GLU_SUERO').gt(0)&n('imc').between(10,80)
  entry={'wave':year,'matched':len(d),'eligible_support_only':int(ok.sum())}
  for k,col in [('GLU_SUERO','LBXGLU'),('imc','BMXBMI'),('san04','fasting_hours')]:
   v=n(k)[ok];ref=src[col];entry[col+'_median']=float(v.median());entry[col+'_source_median']=float(ref.median());entry[col+'_SMD']=float((v.mean()-ref.mean())/np.sqrt((v.var()+ref.var())/2));entry[col+'_outside_source_range']=float((~v.between(ref.min(),ref.max())).mean())
  rows.append(entry)
 return rows
def angle(root):
 p=root/'R06_extra_sources/clinical_external_intake/SexIndependentAngle_Mendeley_v1.zip'
 NS={'table':'urn:oasis:names:tc:opendocument:xmlns:table:1.0','text':'urn:oasis:names:tc:opendocument:xmlns:text:1.0','office':'urn:oasis:names:tc:opendocument:xmlns:office:1.0'}
 def attr(n,k):return '{'+NS[n]+'}'+k
 with zipfile.ZipFile(p) as outer:
  with zipfile.ZipFile(io.BytesIO(outer.read(outer.namelist()[0]))) as inner:xx=ET.fromstring(inner.read('content.xml'))
 tab=next(t for t in xx.findall('.//table:table',NS) if t.attrib.get(attr('table','name'))=='S1_Data_used_in_Manuscript');rows=[]
 for r in tab.findall('.//table:table-row',NS):
  vals=[]
  for c in r.findall('table:table-cell',NS):
   v=c.attrib.get(attr('office','value'))
   if v is None:v=' '.join(''.join(x.itertext()) for x in c.findall('text:p',NS))
   vals.extend([v]*max(0,min(int(c.attrib.get(attr('table','number-columns-repeated'),1)),18-len(vals))))
   if len(vals)>=18:break
  if any(vals):rows.append(vals+['']*(18-len(vals)))
 h=next(i for i,r in enumerate(rows) if 'Patient Number' in r);d=pd.DataFrame(rows[h+1:],columns=rows[h])
 def n(c):return pd.to_numeric(d[c],errors='coerce')
 x=pd.DataFrame({'pid':n('Patient Number'),'BMXBMI':n('Mass (avg) (kg)')/n('Height (avg) (m)')**2,'LBXGLU':n('FBG (mg/dL)'),'LBXTR':n('Triglycerides (mg/dL)'),'LBXGH':n('HbA1c (%)')})
 x=x[x.pid.notna()&(x[['BMXBMI','LBXGLU','LBXTR','LBXGH']]>0).all(axis=1)];assert len(x)==114 and x.pid.is_unique
 return x
def diabetia(root):
 p=root/'R06_extra_sources/clinical_external_intake/DiabetIA_Original_2023.zip'
 cols=['cx_curp','age_at_wx','cs_sex','window','fn_fasting_glucose_mean','fn_fasting_glucose_count','fn_hemoglobin_mean','fn_hemoglobin_count','fn_triglycerides_mean','fn_triglycerides_count','fn_weight_mean','fn_height_mean','fn_weight_count','fn_height_count']
 fs=[]
 with zipfile.ZipFile(p) as z,z.open('hk_database.csv') as f:
  for d in pd.read_csv(f,usecols=cols,chunksize=20000,dtype={'cx_curp':'string'},low_memory=False):
   panel=['fn_fasting_glucose_mean','fn_hemoglobin_mean','fn_triglycerides_mean','fn_weight_mean','fn_height_mean'];cnt=['fn_fasting_glucose_count','fn_hemoglobin_count','fn_triglycerides_count','fn_weight_count','fn_height_count']
   m=d.age_at_wx.ge(20)&d.cs_sex.isin(['M','F'])&(d[panel]>0).all(axis=1)&(d[cnt]>0).all(axis=1)
   x=d[m].copy()
   fs.append(pd.DataFrame({'pid':x.cx_curp,'RIDAGEYR':x.age_at_wx.clip(upper=80),'BMXBMI':x.fn_weight_mean/x.fn_height_mean**2,'LBXGLU':x.fn_fasting_glucose_mean,'LBXTR':x.fn_triglycerides_mean,'LBXGH':x.fn_hemoglobin_mean,'repeat_counts':(x[cnt]>=2).all(axis=1)}))
 x=pd.concat(fs,ignore_index=True);assert len(x)==7288 and x.pid.nunique()==5137
 return x
def reduced_prediction(src,d,feats,seed):
 fi,ca=source_split(src,seed);Xm=src[feats].to_numpy(float);yy=src.LBXGH.to_numpy();X=np.column_stack([np.ones(len(Xm)),Xm]);co=np.linalg.lstsq(X[fi],yy[fi],rcond=None)[0]
 j=bin_id(src.LBXGLU.to_numpy()[ca]);err=abs(yy[ca]-X[ca]@co);q=np.array([quantile(err[j==k]) for k in range(3)])
 xp=np.column_stack([np.ones(len(d)),d[feats].to_numpy(float)]);p=xp@co;qq=q[bin_id(d.LBXGLU.to_numpy())]
 return scores(d.LBXGH.to_numpy(),p-qq,p+qq,p)
def reduced_nonlinear(src,d,seed):
 # Exact feature-specific source-only L4, S4, G4, T4. No imputed fasting time.
 fi,ca=source_split(src,seed);y=src.LBXGH.to_numpy();g=src.LBXGLU.to_numpy();gg=d.LBXGLU.to_numpy();j=bin_id(g[ca]);yj=d.LBXGH.to_numpy()
 from scipy.optimize import nnls
 from sklearn.tree import DecisionTreeRegressor
 for name in ('L4','S4','G4','T4'):
  if name=='T4':
   features=FEATURES[:-1];X=src[features].to_numpy();Z=d[features].to_numpy();tr=DecisionTreeRegressor(max_depth=5,min_samples_leaf=40,random_state=seed).fit(X[fi],y[fi]);ix=route(tr,X[fi]);qleaf={i:np.quantile(y[fi][ix==i],[.05,.5,.95]) for i in np.unique(ix)}
   a=np.stack([qleaf[i] for i in route(tr,X[ca])]);b=np.stack([qleaf[i] for i in route(tr,Z)]);r=np.maximum(a[:,0]-y[ca],y[ca]-a[:,2]);q=np.maximum(0,[quantile(r[j==k]) for k in range(3)]);q=q[bin_id(gg)];yield name,scores(yj,b[:,0]-q,b[:,2]+q,b[:,1]);continue
  f={'L4':'log_fasting','S4':'spline_fasting','G4':'gam_fasting'}[name]
  if name=='G4':
   Z=gam_z(src);D=gam_z(d.assign(fasting_hours=11.));Z=np.delete(Z,[4,10],axis=1);D=np.delete(D,[4,10],axis=1);G=gam_g(g);H=gam_g(gg)
  else:
   Z=zbasis(src,f)[:,:-1];D=zbasis(d.assign(fasting_hours=11.),f)[:,:-1];G=gbasis(g,f);H=gbasis(gg,f)
  X=np.column_stack([Z,G]);XP=np.column_stack([D,H])
  if name=='S4':
   Q,_=np.linalg.qr(Z[fi],mode='reduced');gc,_=nnls(G[fi]-Q@(Q.T@G[fi]),y[fi]-Q@(Q.T@y[fi]));zc=np.linalg.lstsq(Z[fi],y[fi]-G[fi]@gc,rcond=None)[0];coef=np.r_[zc,gc]
  elif name=='G4':
   pen=np.eye(X.shape[1])*.5;pen[0,0]=0;coef=np.linalg.solve(X[fi].T@X[fi]+pen,X[fi].T@y[fi])
  else:coef=np.linalg.lstsq(X[fi],y[fi],rcond=None)[0]
  err=abs(y[ca]-X[ca]@coef);q=np.array([quantile(err[j==k]) for k in range(3)])[bin_id(gg)];p=XP@coef;yield name,scores(yj,p-q,p+q,p)
def main(root,out):
 src=source_cohort(root/'R06_work/J');pd.DataFrame(mx_support(root,src)).to_csv(out/'ensanut_support.csv',index=False)
 a=angle(root);b=diabetia(root);cn=china(root);rows=[];patient_sum=np.zeros(len(b))
 for seed in range(20261001,20261201):
  aa=reduced_prediction(src,a,['BMXBMI','LBXGLU','LBXTR'],seed);bb=reduced_prediction(src,b,FEATURES[:-1],seed);patient_sum+=bb[:,0]
  for name,v,mask in [('SexAngle_BMI_G_TG',aa,np.ones(len(a),bool)),('DiabetIA_window_A4',bb,np.ones(len(b),bool)),('DiabetIA_all_counts_ge2',bb,b.repeat_counts.to_numpy())]:
   z=v[mask].mean(axis=0);z[-1]=z[-1]**.5;rows.append([seed,name,'all',int(mask.sum()),*z])
  for name,v in reduced_nonlinear(src,cn,seed):
   for group,mask in [('all',np.ones(len(cn),bool)),('T2D',cn.case.to_numpy()),('NGT',~cn.case.to_numpy())]:
    z=v[mask].mean(axis=0);z[-1]=z[-1]**.5;rows.append([seed,'China_'+name,group,int(mask.sum()),*z])
  if seed==20261001: print('secondary first seed',flush=True)
 d=pd.DataFrame(rows,columns=['seed','cohort_model','group','n','coverage','width','interval_score','mae','rmse']);d.to_csv(out/'secondary_splits.csv',index=False);d.groupby(['cohort_model','group','n']).mean(numeric_only=True).drop(columns='seed').reset_index().to_csv(out/'secondary_aggregate.csv',index=False)
 v=b.assign(c=patient_sum/200).groupby('pid').c.mean().to_numpy();rng=np.random.default_rng(20261226);boots=np.mean(rng.choice(v,(1000,len(v)),replace=True),axis=1)
 (out/'secondary_QA.json').write_text(json.dumps({'seeds':200,'DiabetIA_windows':len(b),'DiabetIA_persons':len(v),'DiabetIA_equal_patient_mean_coverage':float(v.mean()),'patient_bootstrap_95pct':np.quantile(boots,[.025,.975]).tolist(),'DiabetIA_limit':'processed nonconcurrent imputed aggregate windows; noncommercial; patient mean not exam coverage','SexAngle_n':len(a),'ENSANUT_role':'support only; no outcomes scored','excluded':{'Iraq':'units absent in data/readme; 23 positive FBS rows; no fasting hours; no verified patients','Jilin':'unit documentation not verified; age/sex/BMI absent','DiabHealth':'source exclusion conflict; missing BMI/fasting','CHNS':'microdata unavailable','KNHANES':'access blocked','NAGALA':'retracted'}},indent=2))
if __name__=='__main__':
 import sys;main(Path(sys.argv[1]),Path(sys.argv[2]))
