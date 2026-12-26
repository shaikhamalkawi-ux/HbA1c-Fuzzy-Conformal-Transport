"""Official ENSANUT 2021 linkage; aggregate summaries only. Hash-pin source bytes."""
import hashlib,json,zipfile
import numpy as np,pandas as pd
from pathlib import Path
KEY=['FOLIO_I','FOLIO_INT']
BLOOD='ensasangre21_entrega_w_integrada.csv.csv.zip'
BODY='ensaantro21_entrega_w_17_12_2021.csv.csv.zip'
def read(cache,n):
    p=Path(cache)/n
    m=next(v for v in json.loads((Path(__file__).parent/'official_manifest_r04.json').read_text()) if v['year']==2021 and v['filename']==n)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=m['sha256']: raise ValueError('source hash mismatch')
    with zipfile.ZipFile(p) as z:
        with z.open(n.removesuffix('.csv.zip')) as f:d=pd.read_csv(f,encoding='latin1',low_memory=False,dtype={k:str for k in KEY})
    if d[KEY].isna().any().any() or d.duplicated(KEY).any() or d.FOLIO_INT.duplicated().any():raise ValueError('invalid key')
    return d
def cohort2021(cache):
    b=read(cache,BLOOD);a=read(cache,BODY)
    f={'blood_integrated':len(b),'anthropometry':len(a)}
    labs=['valor_GLU_SUERO','valor_TRIG','valor_HB1AC']
    for c in labs+['h0303','san04','ponde_vv']:b[c]=pd.to_numeric(b[c],errors='coerce')
    d=b.copy()
    def gate(name,mask):
        nonlocal d
        d=d.loc[mask].copy();f[name]=len(d)
    gate('adult_age',d.h0303>=20)
    gate('complete_positive_labs',d[labs].gt(0).all(axis=1))
    cols=['h0302','h0303','an01_1','an01_2','an04_1','an04_2','an03','an05','an06','an11','an12_1','an12_2','an15_1','an15_2','an14','an16']
    d=d.merge(a[KEY+cols],on=KEY,how='left',validate='one_to_one',suffixes=('','_a'),indicator=True)
    gate('exact_body_match',d._merge.eq('both'))
    if not ((d.h0302==d.h0302_a)&(d.h0303==d.h0303_a)).all():raise ValueError('age sex discordance')
    f['age_sex_match']=len(d)
    gate('fasting_8_to_under_24',d.san04.between(8,24,inclusive='left'))
    gate('positive_venous_weight',d.ponde_vv.gt(0))
    gate('exclude_reported_pregnancy_or_unknown',~pd.to_numeric(d.an06,errors='coerce').isin([1,3,9]))
    # Official 2021 questionnaire: <60 ordinary standing measurements;
    # >=60 dedicated standing weight/tall columns, no knee-height substitution.
    older=d.h0303>=60
    f['age60plus_before_standing_gate']=int(older.sum())
    code=lambda c:pd.to_numeric(d[c],errors='coerce')
    gate('standing_no_amputation_older',(~older)|(code('an11')==4))
    older=d.h0303>=60
    for k,l,r in [('w1','an01_1','an12_1'),('w2','an01_2','an12_2'),('h1','an04_1','an15_1'),('h2','an04_2','an15_2'),('ws','an03','an14'),('hs','an05','an16')]:
        d[k]=np.where(older,code(r),code(l))
    gate('valid_standing_pairs',d.ws.eq(1)&d.hs.eq(1)&d[['w1','w2','h1','h2']].gt(0).all(axis=1)&d[['w1','w2']].lt(222.22).all(axis=1)&d[['h1','h2']].lt(222.2).all(axis=1))
    d['BMXBMI']=d[['w1','w2']].mean(axis=1)/(d[['h1','h2']].mean(axis=1)/100)**2
    d['replicate_ok']=(abs(d.w1-d.w2)<.4-1e-10)&(abs(d.h1-d.h2)<1-1e-10)
    f['replicate_discrepant']=int((~d.replicate_ok).sum())
    d=d.rename(columns={'h0303':'RIDAGEYR','valor_GLU_SUERO':'LBXGLU','valor_TRIG':'LBXTR','valor_HB1AC':'LBXGH','san04':'fasting_hours','ponde_vv':'survey_weight'})
    d.RIDAGEYR=d.RIDAGEYR.clip(upper=80)
    cols=['RIDAGEYR','BMXBMI','LBXGLU','LBXTR','LBXGH','fasting_hours','survey_weight']
    relaxed=d[cols].apply(pd.to_numeric,errors='raise')
    gate('eligible_primary',d.replicate_ok)
    x=d[cols].apply(pd.to_numeric,errors='raise').reset_index(drop=True)
    f.update(age_groups=[int((x.RIDAGEYR<40).sum()),int(((x.RIDAGEYR>=40)&(x.RIDAGEYR<65)).sum()),int((x.RIDAGEYR>=65).sum())],
        age60plus_eligible=int((x.RIDAGEYR>=60).sum()), fasting_hours_range=[float(x.fasting_hours.min()),float(x.fasting_hours.max())],fasting_hours_median=float(x.fasting_hours.median()),bmi_range=[float(x.BMXBMI.min()),float(x.BMXBMI.max())],bmi_median=float(x.BMXBMI.median()),glucose_range=[float(x.LBXGLU.min()),float(x.LBXGLU.max())])
    return x,relaxed.reset_index(drop=True),f
