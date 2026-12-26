"""Official ENSANUT 2018-19 linkage. No participant-level output."""
import hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
KEY=['UPM','VIV_SEL','HOGAR','NUMREN']
BLOOD='DetBioCronicosAdultos.csv.csv.zip'
ANTHRO='CN_ANTROPOMETRIA.csv.csv.zip'
def read(cache,n):
    p=Path(cache)/n
    m=next(x for x in json.loads((Path(__file__).parent/'official_manifest_r05.json').read_text()) if x['filename']==n)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=m['sha256'] or p.stat().st_size!=m['bytes']:raise ValueError('source bytes changed: '+n)
    with zipfile.ZipFile(p) as z:
        d=pd.read_csv(z.open(n.removesuffix('.csv.zip')),encoding='latin1',low_memory=False)
    for k in KEY:
        d[k]=pd.to_numeric(d[k],errors='raise').astype('int64')
    if d[KEY].isna().any().any() or d.duplicated(KEY).any():raise ValueError('invalid keys')
    return d
def cohort2018(cache):
    b=read(cache,BLOOD); a=read(cache,ANTHRO)
    flow={'adult_blood_file':len(b),'anthropometry_file':len(a)}
    labs=['VALOR_GLU_SUERO','VALOR_HB1AC','VALOR_TRIG']
    for c in labs+['EDAD','P5_1','P3','ponderador_glucosa','SEXO']:b[c]=pd.to_numeric(b[c],errors='coerce')
    d=b
    def gate(name,mask):
        nonlocal d
        d=d.loc[mask].copy();flow[name]=len(d)
    gate('adult_age',d.EDAD>=20)
    gate('complete_positive_lab',d[labs].gt(0).all(axis=1))
    gate('successful_venous_draw',d.P3.eq(1))
    cols=['EDAD','SEXO','PESO1_1','PESO1_2','TALLA4_1','TALLA4_2','P3','P5','P6','P11','PESO12_1','PESO12_2','TALLA15_1','TALLA15_2','P14','P16']
    d=d.merge(a[KEY+cols],on=KEY,how='inner',validate='one_to_one',suffixes=('','_a'))
    flow['exact_body_match']=len(d)
    if not ((d.EDAD==d.EDAD_a)&(d.SEXO==d.SEXO_a)).all():raise ValueError('age sex mismatch')
    flow['age_sex_agree']=len(d)
    gate('fasting_8_to_under_24',d.P5_1.between(8,24,inclusive='left'))
    gate('positive_glucose_weight',d.ponderador_glucosa.gt(0))
    gate('exclude_reported_pregnancy_or_unknown',~pd.to_numeric(d.P6_a,errors='coerce').isin([1,3,9]))
    # Blood P6 is a label; anthropometry P6_a is the physiological state.
    # Explicit suffix: P6_a in the merged frame.
    older=d.EDAD>=60
    gate('standing_no_amputation_older',~older|pd.to_numeric(d.P11,errors='coerce').eq(4))
    older=d.EDAD>=60
    code=lambda c:pd.to_numeric(d[c],errors='coerce')
    for new,l,r in [('w1','PESO1_1','PESO12_1'),('w2','PESO1_2','PESO12_2'),('h1','TALLA4_1','TALLA15_1'),('h2','TALLA4_2','TALLA15_2'),('ws','P3_a','P14'),('hs','P5','P16')]:d[new]=np.where(older,code(r),code(l))
    gate('valid_standing_pairs',d.ws.eq(1)&d.hs.eq(1)&d[['w1','w2','h1','h2']].gt(0).all(axis=1)&d[['w1','w2']].lt(222.22).all(axis=1)&d[['h1','h2']].lt(222.2).all(axis=1))
    d['replicate_ok']=(abs(d.w1-d.w2)<.4-1e-10)&(abs(d.h1-d.h2)<1-1e-10)
    flow['replicate_discrepant']=int((~d.replicate_ok).sum())
    d['BMXBMI']=d[['w1','w2']].mean(axis=1)/(d[['h1','h2']].mean(axis=1)/100)**2
    # R04 caps ages at 80 and uses laboratory-positive, not diagnostic censoring.
    d=d.rename(columns={'EDAD':'RIDAGEYR','VALOR_GLU_SUERO':'LBXGLU','VALOR_HB1AC':'LBXGH','VALOR_TRIG':'LBXTR','P5_1':'fasting_hours','ponderador_glucosa':'survey_weight'})
    d.RIDAGEYR=d.RIDAGEYR.clip(upper=80)
    cols=['RIDAGEYR','BMXBMI','LBXGLU','LBXTR','LBXGH','fasting_hours','survey_weight']
    relaxed=d[cols].apply(pd.to_numeric,errors='raise').reset_index(drop=True)
    gate('eligible_primary',d.replicate_ok)
    x=d[cols].apply(pd.to_numeric,errors='raise').reset_index(drop=True)
    flow.update(age_groups=[int((x.RIDAGEYR<40).sum()),int(x.RIDAGEYR.between(40,65,inclusive='left').sum()),int((x.RIDAGEYR>=65).sum())],age60plus_eligible=int((x.RIDAGEYR>=60).sum()), fasting_range=[float(x.fasting_hours.min()),float(x.fasting_hours.max())],fasting_median=float(x.fasting_hours.median()),bmi_range=[float(x.BMXBMI.min()),float(x.BMXBMI.max())],bmi_median=float(x.BMXBMI.median()),glucose_range=[float(x.LBXGLU.min()),float(x.LBXGLU.max())])
    return x,relaxed,flow
if __name__=='__main__':
    import sys
    _,_,f=cohort2018(sys.argv[1]);print(json.dumps(f,indent=2))
