"""R05 frozen-source audit; emits aggregate evidence only, no person-level outputs."""
import argparse,json,time
from pathlib import Path
import numpy as np,pandas as pd
from audit import EPS,GROUPS,bin_id
from official_audit import source_cohort,official_cohort
from wave2021 import cohort2021
from wave2018 import cohort2018
from nhanesL_r05 import cohortL, taylor_domain
from nonlinear_audit import MODELS,fit_model,gbasis,zbasis
from certified_bands_r05 import AdditiveBand,TreeBand,fit_tree,fit_gam,gam_g,gam_z,GAM_KNOTS,FEATURES
MODELS5=MODELS+['gam_fasting','tree_cqr']
METHODS5=['glucose_mondrian','partition_envelope']
METRICS=['coverage_continuum','coverage_all3','coverage_zero','mean_width','mean_interval_score','empty_intersection','mae','rmse']
def make_model(src,seed,model):
    if model=='tree_cqr':return fit_tree(src,seed)
    if model=='gam_fasting':return fit_gam(src,seed)
    z,g,_,q=fit_model(src,seed,model);return z,g,q
def build(d,model,params):
    g=d.LBXGLU.to_numpy(float)
    if model=='tree_cqr':
        band=TreeBand(*params,d[FEATURES].to_numpy(float));return band,np.zeros(len(d)),band.pred
    zc,gc,q=params
    if model=='gam_fasting':
        h=lambda v:np.einsum('...k,k->...',gam_g(v),gc)
        off=gam_z(d)@zc;band=AdditiveBand(h,q,GAM_KNOTS,pwl=True)
    else:
        h=lambda v:np.einsum('...k,k->...',gbasis(v,model),gc)
        off=zbasis(d,model)@zc;band=AdditiveBand(h,q)
    return band,off,off+h(g)
def eval_band(band,off,pred,g,y,e,method):
    support=e if method=='partition_envelope' else 0.
    l,h=band.reduce(g,e,support);l=l+off;h=h+off
    s=[band.evaluate(g*(1+s*e),support) for s in (-1,0,1)]
    a=np.stack([x[0]+off for x in s]);b=np.stack([x[1]+off for x in s])
    ref_l,ref_h=band.evaluate(g,0);ref_l=ref_l+off;ref_h=ref_h+off
    # All three reports and continuum preserve the clean band under propagated support.
    checks=0
    if method=='partition_envelope':
        assert np.all(l<=ref_l+2e-8) and np.all(h>=ref_h-2e-8), 'continuous inclusion'
        assert np.all(a<=ref_l+2e-8) and np.all(b>=ref_h-2e-8), 'scenario inclusion'
        checks=8*len(g)
    cv=(y>=l)&(y<=h);c3=(y>=a)&(y<=b)
    assert not np.any(cv&~c3.all(axis=0)&(abs(y-l)>1e-8)&(abs(y-h)>1e-8))
    width=(b-a).mean(axis=0);score=(b-a+20*np.maximum(a-y,0)+20*np.maximum(y-b,0)).mean(axis=0)
    return np.stack([cv,c3.all(axis=0),c3[1],width,score,l>h,abs(pred-y),(pred-y)**2],axis=1),checks
def summarize_weights(d,waves,bounds):
    mats=[];meta=[]
    age=d.RIDAGEYR.to_numpy();weight=d.survey_weight.to_numpy(float);g=d.LBXGLU.to_numpy(float)
    for wave in waves:
        w=d.wave.eq(wave).to_numpy()
        for group,m in zip(list(GROUPS)+['source_glucose_support'],[np.ones(len(d),bool),age<40,(age>=40)&(age<65),age>=65,(g>=bounds[0])&(g<=bounds[1])]):
            for weighting in ('unweighted','survey_weighted'):
                a=w&m;n=int(a.sum());vec=a.astype(float)*(weight if weighting=='survey_weighted' else 1.)
                mats.append(vec/vec.sum());meta.append((wave,group,weighting,n))
    return np.array(mats),meta

_CTX=None
def run_seed(seed):
    src,d,W,meta,g,y,us,L,Lraw,lg,ly=_CTX
    result=[];raw=[];fitrows=[];checks=0;designsum={}
    for model in MODELS5:
        params=make_model(src,seed,model)
        if model=='tree_cqr':fitrows.append(dict(seed=seed,model=model,leaves=len(params[0]),q0=params[1][0],q1=params[1][1],q2=params[1][2]))
        elif model=='gam_fasting':fitrows.append(dict(seed=seed,model=model,leaves=0,min_glucose_slope=float(np.min(np.cumsum(params[1]))),q0=params[2][0],q1=params[2][1],q2=params[2][2]))
        band,off,pred=build(d,model,params)
        for e in EPS:
            for method in METHODS5:
                vals,nchecks=eval_band(band,off,pred,g,y,e,method);checks+=nchecks
                summary=W@vals;summary[:,-1]=np.sqrt(summary[:,-1])
                for (wave,group,weighting,n),row in zip(meta,summary):
                    if group=='source_glucose_support' and e!=.05:continue
                    result.append((seed,wave,model,e,method,group,weighting,n,*row))
                key=(model,e,method)
                if key not in designsum:designsum[key]=np.zeros((len(L),4))
                designsum[key]+=vals[us][:,[0,3,5,6]]
        # Separate bridge sensitivity, same participants, source parameters and five-percent stress.
        rr,oo,pp=build(Lraw,model,params)
        for method in METHODS5:
            v,t=eval_band(rr,oo,pp,lg,ly,.05,method);checks+=t; r=v.mean(axis=0);r[-1]=np.sqrt(r[-1])
            raw.append((seed,model,method,*r))
    return result,raw,fitrows,checks,designsum

def main(args):
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    src=source_cohort(args.nhanesJ);a,_,fa=cohort2018(args.ensanut2018);b,_,fb=official_cohort(args.ensanut2020);c,_,fc=cohort2021(args.ensanut2021);L,design,fL=cohortL(args.nhanesL)
    waves=['ENSANUT-2018-19','ENSANUT-2020','ENSANUT-2021','NHANES-2021-23']
    frames=[a,b,c,L]
    if len(src)!=2219 or len(a)!=11911 or len(b)!=2120 or len(c)!=2139 or len(L)!=2808:raise ValueError('cohort changed')
    d=pd.concat([v.assign(wave=w) for w,v in zip(waves,frames)],ignore_index=True)
    bounds=[float(src.LBXGLU.min()),float(src.LBXGLU.max())];flows=dict(source_n=len(src),source_glucose_range=bounds,**dict(zip(waves,[fa,fb,fc,fL])))
    for wave,dd in zip(waves,frames):flows[wave]['outside_source_glucose_range']=int((~dd.LBXGLU.between(*bounds)).sum())
    (out/'wave_flow_r05.json').write_text(json.dumps(flows,indent=2)+'\n')
    print('cohorts',[(w,len(v)) for w,v in zip(waves,frames)],'source',len(src),flush=True)
    W,meta=summarize_weights(d,waves,bounds);g=d.LBXGLU.to_numpy(float);y=d.LBXGH.to_numpy(float);us=d.wave.eq(waves[-1]).to_numpy()
    Lraw=L.copy();Lraw.LBXTR=Lraw.LBXTLG;lg=L.LBXGLU.to_numpy(float);ly=L.LBXGH.to_numpy(float)
    result=[];raw=[];fitrows=[];checks=0;designsum={}
    start=time.time()
    global _CTX
    _CTX=(src,d,W,meta,g,y,us,L,Lraw,lg,ly)
    seeds=range(20261001,20261001+args.splits)
    if args.workers>1:
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing as mp
        pool=ProcessPoolExecutor(max_workers=args.workers,mp_context=mp.get_context('fork'))
        completed=pool.map(run_seed,seeds,chunksize=1)
    else:
        pool=None;completed=map(run_seed,seeds)
    for number,(rr,rb,ff,cc,ds) in enumerate(completed,1):
        result.extend(rr);raw.extend(rb);fitrows.extend(ff);checks+=cc
        for k,a in ds.items():
            if k not in designsum:designsum[k]=a
            else:designsum[k]+=a
        if number%10==0 or number==1:print('completed',number,'splits',round(time.time()-start,1),'sec',flush=True)
    if pool:pool.shutdown()
    cols=['seed','wave','model','epsilon','method','group','weighting','n']+METRICS
    dd=pd.DataFrame(result,columns=cols);dd.to_csv(out/'split_metrics_r05.csv',index=False,float_format='%.10g')
    key=cols[1:7];dd.groupby(key)[['n']+METRICS].mean().reset_index().to_csv(out/'r05_aggregate.csv',index=False,float_format='%.9f')
    fit=pd.DataFrame(fitrows);fit.to_csv(out/'fit_checks_r05.csv',index=False)
    sg=dd[dd.group.isin(GROUPS[1:])].groupby(['seed','wave','model','epsilon','method','weighting']).coverage_continuum.min().reset_index()
    r=sg.groupby(['wave','model','epsilon','method','weighting']).coverage_continuum.agg(['mean',lambda x:x.quantile(.025),lambda x:x.quantile(.975)]).reset_index();r.columns=list(r.columns[:5])+['min_mean','min_p025','min_p975'];r.to_csv(out/'r05_subgroup.csv',index=False,float_format='%.9f')
    ww=sg.groupby(['seed','model','epsilon','method','weighting']).coverage_continuum.min().reset_index()
    r=ww.groupby(['model','epsilon','method','weighting']).coverage_continuum.agg(['mean',lambda x:x.quantile(.025),lambda x:x.quantile(.975)]).reset_index();r.columns=list(r.columns[:4])+['min_mean','min_p025','min_p975'];r.to_csv(out/'r05_worst_wave_age.csv',index=False,float_format='%.9f')
    pri=dd.query("epsilon==.05 and method=='partition_envelope' and group=='all' and weighting=='unweighted'")
    paired=[]
    for wave,df in pri.groupby('wave'):
        p=df.pivot(index='seed',columns='model',values=METRICS)
        for m in MODELS5:
            if m=='affine_fasting':continue
            for met in ['coverage_continuum','mean_width','mae','mean_interval_score','empty_intersection']:
                delta=p[met][m]-p[met]['affine_fasting']
                paired.append(dict(wave=wave,model=m,metric=met,mean=delta.mean(),p025=delta.quantile(.025),p975=delta.quantile(.975),positive_splits=int((delta>0).sum())))
    pd.DataFrame(paired).to_csv(out/'r05_paired.csv',index=False,float_format='%.9f')
    raw=pd.DataFrame(raw,columns=['seed','model','method']+METRICS);raw.to_csv(out/'raw_bridge_splits.csv',index=False)
    raw.groupby(['model','method'])[METRICS].mean().reset_index().to_csv(out/'r05_raw_bridge.csv',index=False,float_format='%.9f')
    # Design-based variability of source-split averaged target response, not model-fit uncertainty.
    age=L.RIDAGEYR.to_numpy();masks=[np.ones(len(L),bool),age<40,(age>=40)&(age<65),age>=65];rows=[]
    for key,arr in designsum.items():
        model,e,method=key
        for group,mask in zip(GROUPS,masks):
            for i,metric in enumerate(['coverage_continuum','mean_width','empty_intersection','mae']):
                if metric=='mae' and (e!=.05 or method!='partition_envelope'):continue
                rows.append(dict(model=model,epsilon=e,method=method,group=group,metric=metric,**taylor_domain(L,design,arr[:,i]/args.splits,mask)))
    for m in MODELS5:
        if m=='affine_fasting':continue
        arr=(designsum[(m,.05,'partition_envelope')]-designsum[('affine_fasting',.05,'partition_envelope')])/args.splits
        for group,mask in zip(GROUPS,masks):
            for i,metric in enumerate(['coverage_difference','width_difference','empty_difference','mae_difference']):
                rows.append(dict(model=m+'_minus_affine_fasting',epsilon=.05,method='partition_envelope',group=group,metric=metric,**taylor_domain(L,design,arr[:,i],mask)))
    pd.DataFrame(rows).to_csv(out/'r05_design.csv',index=False,float_format='%.9f')
    q={'splits':args.splits,'models':len(MODELS5),'waves':len(waves),'records':len(d),'split_metric_rows':len(dd),'scalar_inclusion_checks':checks,'elapsed_seconds':round(time.time()-start,2),'survey_design_rows':len(rows)}
    (out/'r05_checks.json').write_text(json.dumps(q,indent=2)+'\n');print(q,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['nhanesJ','nhanesL','ensanut2018','ensanut2020','ensanut2021','out']:p.add_argument('--'+k,required=True)
    p.add_argument('--splits',type=int,default=200);p.add_argument('--workers',type=int,default=1);main(p.parse_args())
