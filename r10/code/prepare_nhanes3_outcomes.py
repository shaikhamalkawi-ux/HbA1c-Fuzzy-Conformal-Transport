"""R07 NHANES III second examination outcome and person-disjoint anchor construction.
CDC NHANES III first lab + second laboratory + second examination public-use files.
Read numeric as written (explicit decimals), excluding codebook flags rather than imputing.
No participant IDs retained in exported research scratch tables; never publish these participant rows.
"""
import json, hashlib, math
from pathlib import Path
import numpy as np
import pandas as pd
import sys

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/tmp/hba1c_r07_data')
p=root/'R06_work/iii/nhanes3'
spec={
 'first_lab':{'SEQN':(1,5),'HSSEX':(15,15),'HSAGEIR':(16,17),'HSAGEU':(18,18),'PHPFAST':(1263,1267),'TGP':(1606,1609),'SGP':(1758,1760),'GHP':(1861,1864),'GHPMETH':(1865,1865),'G1P':(1866,1870)},
 'second_lab':{'SEQN':(1,5),'MXPRDAYS':(9,10),'PHRFAST':(28,32),'TGR':(358,361),'SGR':(499,501),'GHR':(590,593),'GHRMETH':(594,594),'G1R':(595,599)},
 'second_exam':{'SEQN':(1,5),'BMRBMI':(284,287)}
}
miss={'PHPFAST':'88888','TGP':'8888','SGP':'888','GHP':'8888','GHPMETH':'8','G1P':'88888',
      'PHRFAST':'88888','TGR':'8888','GHR':'8888','GHRMETH':'8','G1R':'88888','BMRBMI':'8888'}
def parse(stem):
 fields=spec[stem]
 out=[]
 with open(p/(stem+'.dat')) as f:
  for line in f:
   vals={}
   for k,(a,b) in fields.items():
    s=line[a-1:b]
    vals[k]=float(s) if s.strip() and s.strip()!=miss.get(k) else np.nan
   out.append(vals)
 d=pd.DataFrame(out)
 assert d.SEQN.notna().all() and d.SEQN.is_unique
 return d
a,b,c=(parse(x) for x in spec)
assert set(b.SEQN)==set(c.SEQN)
i=b.merge(c,on='SEQN',validate='one_to_one').merge(a,on='SEQN',validate='one_to_one')
assert len(i)==len(b)
# Target second-lab reference method plasma plus second-lab serum alternative.
# Cohort excludes participants under age 20; standardized ages use top-code 80.
adult=(i.HSAGEU==2)&(i.HSAGEIR>=20)&i.HSSEX.isin([1,2])
elig=adult & i.PHRFAST.between(8,24,inclusive='left') & (i[['BMRBMI','GHR','G1R','TGR']]>0).all(axis=1)& i.GHRMETH.isin([1,2,3,4])
same=elig & i.SGR.gt(0)
repeat=elig & i.G1P.gt(0) & i.PHPFAST.between(8,24,inclusive='left') & i.MXPRDAYS.between(1,52)
# Primary anchor: completely distinct people, first exam only. Restrict to fasted adults, measured positive pairs.
anchor=a.loc[~a.SEQN.isin(i.SEQN) & a.HSAGEU.eq(2) & a.HSAGEIR.ge(20) & a.PHPFAST.between(8,24,inclusive='left')&a.G1P.gt(0)&a.SGP.gt(0)].copy()
assert not set(anchor.SEQN)&set(i.SEQN)
# Repeat contract: calibration reserved by deterministic identifier hash, not outcome data.
# Direction is previous visit G1P divided by current visit G1R minus one, because reference is second visit HbA1c/exam.
split=i.SEQN.map(lambda x: int(hashlib.sha256(f'NHANESIII_R07_person_v1:{int(x)}'.encode()).hexdigest()[:8],16)%2==0)
repcal=adult & i.PHRFAST.between(8,24,inclusive='left')&i.G1R.gt(0)&i.G1P.gt(0)&i.PHPFAST.between(8,24,inclusive='left')&i.MXPRDAYS.between(1,52)&split
reptest=repeat&~split
assert not set(i.loc[repcal,'SEQN'])&set(i.loc[reptest,'SEQN'])
def radii(vals):
 v=np.array(vals,float)
 r={}
 for coverage in [0.9,0.95]:
  def q(x,p):
   k=math.ceil((len(x)+1)*p)
   return float(np.sort(x)[k-1]) if k<=len(x) else float('inf')
  rad=q(abs(v),coverage); lo=max(0,q(-v,1-(1-coverage)/2));hi=max(0,q(v,1-(1-coverage)/2))
  r[f'{int(100*coverage)}_sym']=[rad,rad];r[f'{int(100*coverage)}_asym']=[lo,hi]
 return r
def std(mask,alt_field=None):
 d=i.loc[mask].copy()
 df=pd.DataFrame({'RIDAGEYR':d.HSAGEIR.clip(upper=80),'RIAGENDR':d.HSSEX,'BMXBMI':d.BMRBMI,
    'LBXGLU':d.G1R,'LBXGH':d.GHR,'LBXTR':d.TGR,'fasting_hours':d.PHRFAST,
    'survey_weight':1.,'hba1c_method':d.GHRMETH,'days_between_exams':d.MXPRDAYS})
 if alt_field:df['alternative']=d[alt_field]
 return df.reset_index(drop=True)
T=std(same,'SGR'); V=std(reptest,'G1P'); C=std(elig)
D1=anchor.SGP/anchor.G1P-1; D2=i.loc[repcal,'G1P']/i.loc[repcal,'G1R']-1
R1=radii(D1); R2=radii(D2)
def evalc(T,R):
 d=T.alternative/T.LBXGLU-1
 return {k:float(((d>=-a-1e-12)&(d<=b+1e-12)).mean()) for k,(a,b) in R.items()}
out=root/'r07_private';out.mkdir(exist_ok=True)
for name,df in [('same_visit_outcomes',T),('repeat_visit_heldout_outcomes',V),('all_second_exam_outcomes',C)]:
 df.to_csv(out/(name+'.csv'),index=False)
# Private, ID-free calibration data; do not distribute these CSVs.
pd.DataFrame({'g_reference':anchor.G1P.to_numpy(),'v_alternative':anchor.SGP.to_numpy(),'ratio':D1.to_numpy()}).to_csv(out/'same_visit_anchor_pairs.csv',index=False)
pd.DataFrame({'g_reference':i.loc[repcal,'G1R'].to_numpy(),'v_alternative':i.loc[repcal,'G1P'].to_numpy(),'ratio':D2.to_numpy()}).to_csv(out/'repeat_visit_anchor_pairs.csv',index=False)
qa={'source_files':{stem:{'n':len(df),'sha256':hashlib.sha256((p/(stem+'.dat')).read_bytes()).hexdigest(),'offsets_one_based_inclusive':spec[stem]} for stem,df in [('first_lab',a),('second_lab',b),('second_exam',c)]},
    'source_citation':'CDC/NCHS, NHANES III 1988–1994, Series 11 No. 1A laboratory and No. 3A repeat examination/lab (https://wwwn.cdc.gov/nchs/nhanes/nhanes3/default.aspx)',
    'eligibility':'Age >=20 at interview in years; glucose, HbA1c, reference triglycerides and BMI positive measured; HbA1c method 1–4; measured fasting duration [8,24) h; ages capped 80 to match R06; complete first plasma and alternative report required for paired endpoints. No fasting imputation. Unweighted selected second-exam panel; no population estimates. Second visit HbA1c as released; assay equivalence not asserted.',
    'first_second_linked':len(i),'adult':int(adult.sum()),'all_second_exam_eligible':len(C),'same_visit_outcome_pairs':len(T),
    'repeat_visit_outcome_candidates':int(repeat.sum()),'repeat_visit_contract_calibration_n':int(repcal.sum()),'repeat_visit_holdout_outcome_pairs':len(V),
    'distinct_first_visit_anchor_n':len(anchor),'anchor_person_overlap':0,'repeat_cal_heldout_person_overlap':0,
    'same_contracts_first_visit_nonrepeat':R1,'repeat_contract_previous_over_current':R2,
    'same_visit_containment':evalc(T,R1),'repeat_visit_containment':evalc(V,R2),'repeat_contract_days_median':float(i.loc[repcal,'MXPRDAYS'].median()),'repeat_holdout_days_median':float(V.days_between_exams.median()),
    'same_visit_method_counts':T.hba1c_method.value_counts().to_dict(),
    'repeat_visit_method_counts':V.hba1c_method.value_counts().to_dict(),
    'fixed5_same':float((abs(T.alternative/T.LBXGLU-1)<=0.05+1e-12).mean()),
    'fixed5_repeat_holdout':float((abs(V.alternative/V.LBXGLU-1)<=0.05+1e-12).mean()),
    'interpretation':'Previously R06 used NHANES III first/repeat glucose disagreement anchors without second-exam HbA1c outcome tests. R07 uses unweighted selected reexamination outcome panel, not a new country nor pristine untouched cohort; first-visit anchor excludes every second-exam ID. Actual cross-visit report substitution includes biological/time change; not pure assay error. Repeat outcome and contract subsets split by ID hash. Source model training remains NHANES 2017–2018 only.'}
(out/'intake_QA.json').write_text(json.dumps(qa,indent=2)+'\n')
print(json.dumps({k:v for k,v in qa.items() if k!='source_files'},indent=2))
