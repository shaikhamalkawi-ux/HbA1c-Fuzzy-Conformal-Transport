"""Descriptive paired-glucose pilot, not a model evaluation or prospective clinical validation.
Requires original Mendeley Chile ENS 2016-17 archive, pandas, numpy, pyreadstat.
No individual records are written. Usage: python chile_pair_kickoff.py ORIGINAL.zip
"""
import sys, json, io, zipfile, tempfile, hashlib, math
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadstat

p=Path(sys.argv[1])
sha=hashlib.sha256(p.read_bytes()).hexdigest()
assert sha=='7cf0077d29a013c9f9a721462bc47a540a8b0f2170ce9c5e69ccf30ba29d6823'
with zipfile.ZipFile(p) as outer:
    assert outer.testzip() is None
    nested=next(n for n in outer.namelist() if n.lower().endswith('.sav.zip'))
    with zipfile.ZipFile(io.BytesIO(outer.read(nested))) as inner:
        assert inner.testzip() is None
        raw=inner.read(next(n for n in inner.namelist() if n.lower().endswith('.sav')))
cols=['IdEncuesta','Edad','Sexo','Glucosa','Hemoglobina_A1C','aux_Hemoglobina_A1C','Trigliceridos','IMC','Horas_ayuno','m3p1']
with tempfile.TemporaryDirectory() as td:
    f=Path(td)/'d.sav'; f.write_bytes(raw)
    d,_=pyreadstat.read_sav(str(f),usecols=cols)
assert d.IdEncuesta.nunique()==len(d)==6233
adult=d.Edad.ge(20)&d.Sexo.isin([1,2])
fast=d.Horas_ayuno.ge(8)&d.Horas_ayuno.lt(24)
pairs=adult&fast&d.Glucosa.gt(0)&d.m3p1.gt(0)
full=(d[['Glucosa','aux_Hemoglobina_A1C','Trigliceridos','IMC']]>0).all(axis=1)
numeric=pd.to_numeric(d.Hemoglobina_A1C,errors='coerce').notna()
strict=adult&fast&full&numeric
assert strict.sum()==1182 and pairs.sum()==4628
r=(d.m3p1/d.Glucosa-1)
# Pre-specified deterministic person-wise 50:50 hashing for a descriptive split.
def side(i):
    return int(hashlib.sha256(('R06-pilot-20261226:'+str(i)).encode()).hexdigest(),16)%2
cal=d.IdEncuesta.map(side)==0

def empirical_quantile(x, level):
    x=np.sort(np.asarray(x)); k=math.ceil((len(x)+1)*level)
    return float(x[k-1]) if k<=len(x) else float('inf')

def describe(mask):
    x=r[mask]; ax=x.abs()
    return {'n':int(len(x)), 'median_pct':float(100*x.median()),
        'abs_median_pct':float(100*ax.median()),
        'signed_p025_p975_pct':[float(100*x.quantile(.025)),float(100*x.quantile(.975))],
        'abs_p95_pct':float(100*ax.quantile(.95)),
        'abs_within_fixed_scenarios_pct':{str(e):float(100*(ax<=e/100+1e-12).mean()) for e in (2,5,10)},
    }

res={'status':'exploratory retrospective pilot; no model trained, no HbA1c prediction coverage estimated',
     'source_doi':'10.17632/3myh3nzcy3.1','sha256':sha,
     'relative_disagreement':'capillary result / laboratory glucose - 1',
     'eligibility':'age >=20, fasting [8,24)h, positive measurements, coded sex; strict additionally positive BMI/TG/HbA1c and numeric original HbA1c',
     'all_eligible_pairs':describe(pairs),'strict_numeric_HbA1c_rows':int(strict.sum()),
     'pairs_among_strict_HbA1c_rows':describe(pairs&strict),
     'calibration_split_n':int((pairs&cal).sum()),'evaluation_split_n':int((pairs&~cal).sum()),
     'split_experiment':{},
     'caveats':['Capillary/laboratory disagreement includes different matrices/devices/timing and is not a pure instrument error or latent truth estimate.',
     'HbA1c was selectively measured for diagnosed diabetes or capillary glucose >=100; the strict panel is not a population validation sample.',
     'Observed split proportions are unweighted descriptive quantities. Split-conformal finite-sample containment would require applicable exchangeability; complex survey and cross-country transfer are not established by this pilot.',
     'This cohort was previously inspected overall, so this split is an exploratory feasibility check, not a genuinely untouched holdout.']}
for level in (.90,.95):
    rc=r[pairs&cal].to_numpy()
    sym=empirical_quantile(np.abs(rc),level)
    a=max(0,empirical_quantile(-rc,1-(1-level)/2))
    b=max(0,empirical_quantile(rc,1-(1-level)/2))
    def evaluate(mask):
        x=r[mask].to_numpy()
        return {'n':len(x),'symmetric_containment_pct':float(100*np.mean(np.abs(x)<=sym+1e-12)),
         'asymmetric_containment_pct':float(100*np.mean((x>=-a-1e-12)&(x<=b+1e-12)))}
    res['split_experiment'][str(level)]={'symmetric_radius_pct':100*sym,
        'asymmetric_lower_upper_pct':[100*a,100*b],
        'all_heldout_pairs':evaluate(pairs&~cal),'heldout_selected_HbA1c_complete_pairs':evaluate(pairs&strict&~cal)}
out=Path(__file__).with_name('R06_Chile_Pair_Pilot_Results.json')
out.write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
