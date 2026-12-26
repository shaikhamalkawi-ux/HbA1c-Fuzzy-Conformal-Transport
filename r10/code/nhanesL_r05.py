"""CDC 2021–23 intake with complete-case domain and full positive-weight design frame."""
from pathlib import Path
import hashlib,json,numpy as np,pandas as pd
PARTS={'DEMO':['SEQN','RIDAGEYR','SDMVSTRA','SDMVPSU'],'BMX':['SEQN','BMXBMI'],'GHB':['SEQN','LBXGH'],'GLU':['SEQN','LBXGLU','WTSAF2YR'],'TRIGLY':['SEQN','LBXTLG'],'FASTQX':['SEQN','PHAFSTHR','PHAFSTMN']}
def read(cache):
    cache=Path(cache);m=json.loads((Path(__file__).parent/'nhanesL_manifest_r05.json').read_text())
    frames={}
    for k,cols in PARTS.items():
        p=cache/(k+'_L.xpt');raw=p.read_bytes();e=next(v for v in m if v['file']==p.name)
        if hashlib.sha256(raw).hexdigest()!=e['sha256'] or len(raw)!=e['bytes']:raise ValueError('source bytes changed '+p.name)
        d=pd.read_sas(p,format='xport')[cols]
        if d.SEQN.isna().any() or d.SEQN.duplicated().any():raise ValueError('bad SEQN')
        if k=='GLU':
            # SAS XPORT numeric zero can appear as 5.3976e-79 in pandas;
            # CDC codebook and Drive CSV identify exactly 635 zero weights.
            d['WTSAF2YR']=d.WTSAF2YR.mask(d.WTSAF2YR.abs()<1e-60,0.)
            if int(d.WTSAF2YR.eq(0).sum())!=635:raise ValueError('weight zero count differs from CDC codebook')
        frames[k]=d
    return frames
def cohortL(cache):
    a=read(cache);f={k+'_rows':len(v) for k,v in a.items()}
    design=a['DEMO'].merge(a['GLU'][['SEQN','WTSAF2YR']],on='SEQN',validate='one_to_one')
    design=design[design.WTSAF2YR.gt(0)].copy()
    assert design[['SDMVSTRA','SDMVPSU']].notna().all().all()
    d=a['DEMO']
    for k in ('BMX','GHB','GLU','TRIGLY','FASTQX'):
        d=d.merge(a[k],on='SEQN',validate='one_to_one');f['matched_'+k]=len(d)
    def gate(k,mask):
        nonlocal d
        d=d.loc[mask].copy();f[k]=len(d)
    gate('adult_age',d.RIDAGEYR.ge(20))
    gate('positive_fasting_weight',d.WTSAF2YR.gt(0))
    gate('complete_positive_panel',d[['BMXBMI','LBXGH','LBXGLU','LBXTLG']].gt(0).all(axis=1))
    d['fasting_hours']=d.PHAFSTHR+d.PHAFSTMN/60
    gate('food_fast_8_to_under_24h',d.fasting_hours.between(8,24,inclusive='left'))
    d['LBXTR']=-12.19+.9785*d.LBXTLG
    gate('positive_bridged_TG',d.LBXTR.gt(0))
    d['survey_weight']=d.WTSAF2YR
    d=d.sort_values('SEQN').reset_index(drop=True)
    f.update(eligible=len(d),age_groups=[int((d.RIDAGEYR<40).sum()),int(d.RIDAGEYR.between(40,65,inclusive='left').sum()),int((d.RIDAGEYR>=65).sum())], strata=int(design.SDMVSTRA.nunique()),psus=int(design[['SDMVSTRA','SDMVPSU']].drop_duplicates().shape[0]),design_positive_weight=len(design),fasting_range=[float(d.fasting_hours.min()),float(d.fasting_hours.max())],glucose_range=[float(d.LBXGLU.min()),float(d.LBXGLU.max())])
    return d,design,f
def match_drive(cache,drive):
    a=read(cache);rows=[]
    for k in ('DEMO','BMX','GLU','GHB','TRIGLY'):
        d=pd.read_csv(Path(drive)/(k+'_L.csv'),low_memory=False)
        d.columns=[x.strip() for x in d.columns]
        x=a[k]; y=d.dropna(subset=['SEQN']).copy()
        if y.SEQN.duplicated().any():raise ValueError('duplicate Drive SEQN '+k)
        j=x.merge(y,on='SEQN',suffixes=('_cdc','_drive'),validate='one_to_one')
        cols=PARTS[k][1:]; mismatches={}
        for c in cols:
            l=pd.to_numeric(j[c+'_cdc'],errors='coerce');r=pd.to_numeric(j[c+'_drive'],errors='coerce')
            ok=np.isclose(l,r,rtol=2e-8,atol=2e-8,equal_nan=True)
            mismatches[c]=int((~ok).sum())
        rows.append(dict(component=k,cdc_rows=len(x),drive_rows=len(y),matched=len(j),missing_in_drive=len(x)-len(j),extra_in_drive=len(y)-len(j),mismatch=mismatches,drive_sha256=hashlib.sha256((Path(drive)/(k+'_L.csv')).read_bytes()).hexdigest()))
    return rows
def taylor_domain(d,design,values,mask):
    # Ratio Taylor linearization using all positive fasting-weight PSUs; zero for excluded domain records.
    w=d.survey_weight.to_numpy();v=np.asarray(values,float);mask=np.asarray(mask,bool)
    den=w[mask].sum();mu=float(np.sum(w[mask]*v[mask])/den)
    a=d[['SEQN','SDMVSTRA','SDMVPSU']].copy();a['u']=np.where(mask,w*(v-mu)/den,0.)
    u=a.groupby(['SDMVSTRA','SDMVPSU']).u.sum()
    psu=design[['SDMVSTRA','SDMVPSU']].drop_duplicates().set_index(['SDMVSTRA','SDMVPSU']).index
    u=u.reindex(psu,fill_value=0.)
    var=0.;df=0
    for _,g in u.groupby(level=0):
        m=len(g)
        if m<2:raise ValueError('singleton full design stratum')
        var+=m/(m-1)*float(((g-g.mean())**2).sum());df+=m-1
    from scipy.stats import t
    se=np.sqrt(var);h=float(t.ppf(.975,df))*se
    return dict(estimate=mu,se=float(se),lower=mu-h,upper=mu+h,df=df,domain_n=int(mask.sum()))
