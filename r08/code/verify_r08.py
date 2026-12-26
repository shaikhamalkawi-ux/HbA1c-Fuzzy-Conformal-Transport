"""Reconcile persisted aggregate tables with split/replicate rows, no participant data."""
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np
def main():
 p=argparse.ArgumentParser();p.add_argument('--results',required=True);p.add_argument('--out',required=True);a=p.parse_args();r=Path(a.results)
 d=pd.read_csv(r/'r08_comparison_splits.csv'); A=pd.read_csv(r/'r08_comparison_aggregate.csv'); keys=['bootstrap','model','cohort','n','level','method']; metrics=list(d.columns[7:])
 rec=d.groupby(keys)[metrics].mean().reset_index().merge(A,on=keys,suffixes=('_calc','_stored'),validate='1:1')
 assert len(rec)==len(A)
 errs=[]
 for m in metrics:
  x=rec[m+'_calc'];y=rec[m+'_stored']
  assert x.isna().equals(y.isna());mask=x.notna()
  assert np.allclose(x[mask],y[mask],atol=1e-10,rtol=1e-10)
  if mask.any():errs.append(float(np.max(abs(x[mask]-y[mask]))))
 finite=d.issued>0;assert np.allclose(d.loc[finite,'issued']*d.loc[finite,'coverage_issued'],d.loc[finite,'coverage_all'])
 assert (d.loc[~finite,'coverage_all']==0).all() and d.loc[~finite,'width'].isna().all()
 assert (d.coverage_all<=d.issued+1e-12).all()
 h=d[d.method.isin(['sym_selected','sym_fixed','asym_selected','asym_fixed'])&finite]
 assert (1-h.coverage_all<=h.joint_miss+1e-12).all()
 e=pd.read_csv(r/'r08_simulation_replicates.csv');E=pd.read_csv(r/'r08_simulation_aggregate.csv');k=list(e.columns[1:7]);ms=list(e.columns[7:])
 z=e.groupby(k)[ms].mean().reset_index().merge(E,on=k,suffixes=('_calc','_stored'),validate='1:1')
 assert len(z)==216
 for m in ms:
  assert np.allclose(z[m+'_calc'],z[m+'_stored'],atol=1e-10)
 assert np.allclose(e.hull_width-e.union_length,e.gap_length,atol=1e-10)
 assert np.allclose(e.coverage_hull-e.coverage_union,e.gap_hit,atol=1e-10)
 assert (e.coverage_union>=e.coverage_reference-1e-12).all()
 ad=pd.read_csv(r/'r08_assay_splits.csv');ag=pd.read_csv(r/'r08_assay_aggregate.csv')
 k=['model','method_code','n','method'];ms=list(ad.columns[5:]); z=ad.groupby(k)[ms].mean().reset_index().merge(ag,on=k,suffixes=('_calc','_stored'),validate='1:1')
 assert len(z)==80
 for m in ms:assert np.allclose(z[m+'_calc'],z[m+'_stored'],atol=1e-10,equal_nan=True)
 assert ad.groupby('method_code').n.first().sum()==733
 qa={'comparison_split_rows':len(d),'aggregate_rows':len(A),'max_aggregate_abs_error':max(errs),'all_case_issuance_identity_checks':len(d),'finite_hull_event_checks':len(h),'simulation_replicate_rows':len(e),'simulation_aggregate_rows':len(E),'simulation_geometry_identity_checks':len(e)*3,'assay_split_rows':len(ad),'assay_aggregate_rows':len(ag),'assay_counts_sum':733,'all_pass':True}
 Path(a.out).write_text(json.dumps(qa,indent=2));print(qa)
if __name__=='__main__':main()
