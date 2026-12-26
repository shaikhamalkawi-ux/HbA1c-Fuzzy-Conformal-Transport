"""R04: matched official waves, frozen-source nonlinear monotone-glucose audit.
No participant-level export. All stress magnitudes hypothetical.
"""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import nnls
from audit import EPS, BINS, METHODS, GROUPS, quantile, bin_id, metrics
from official_audit import source_cohort, official_cohort
from wave2021 import cohort2021

MODELS=['affine_full','affine_fasting','log_fasting','spline_fasting']
KNOTS=np.array([100.,126.,180.])
def gbasis(g,model):
    g=np.asarray(g,dtype=float)
    if model=='log_fasting':return np.log(g/100.)[...,None]
    if model=='spline_fasting':
        return np.stack([np.minimum(g,100)/100,np.clip(g-100,0,26)/100,np.clip(g-126,0,54)/100,np.maximum(g-180,0)/100],axis=-1)
    return (g/100.)[...,None]
def zbasis(d,model):
    a=(d.RIDAGEYR.to_numpy(float)-50)/20;b=(d.BMXBMI.to_numpy(float)-30)/10;t=d.LBXTR.to_numpy(float)
    cols=[np.ones(len(d)),a,b]
    if model=='spline_fasting':
        cols+=[np.maximum(a+.5,0),np.maximum(a-.75,0),np.maximum(b+.5,0),np.maximum(b,0)]
    cols+=[np.log(t/150.) if model in ('log_fasting','spline_fasting') else (t-150)/100]
    if model!='affine_full':cols+=[(d.fasting_hours.to_numpy(float)-11)/4]
    return np.column_stack(cols)
def source_split(d,seed):
    rng=np.random.default_rng(seed);age=d.RIDAGEYR.to_numpy(float);fi=[];ca=[]
    for mask in (age<40,(age>=40)&(age<65),age>=65):
        ix=rng.permutation(np.flatnonzero(mask));k=int(.8*len(ix));fi.extend(ix[:k]);ca.extend(ix[k:])
    return np.array(fi),np.array(ca)
def fit_model(d,seed,model):
    fi,ca=source_split(d,seed);g=d.LBXGLU.to_numpy(float);y=d.LBXGH.to_numpy(float)
    Z=zbasis(d,model);G=gbasis(g,model)
    if model=='spline_fasting':
        # Profile out free nuisance coefficients by orthogonal projection.
        # NNLS solves globally optimal constrained least squares of glucose slopes.
        Q,_=np.linalg.qr(Z[fi],mode='reduced')
        gr=G[fi]-Q@(Q.T@G[fi]);yr=y[fi]-Q@(Q.T@y[fi])
        gc,_=nnls(gr,yr);zc=np.linalg.lstsq(Z[fi],y[fi]-G[fi]@gc,rcond=None)[0]
        if (gc<0).any():raise AssertionError('nonmonotonic spline')
    else:
        q=np.linalg.lstsq(np.column_stack([Z[fi],G[fi]]),y[fi],rcond=None)[0];zc=q[:Z.shape[1]];gc=q[Z.shape[1]:]
    res=np.abs(y[ca]-Z[ca]@zc-G[ca]@gc);j=bin_id(g[ca]);qs=np.array([quantile(res[j==k]) for k in range(3)])
    return zc,gc,quantile(res),qs
def snap(x):
    # Round-off correction only at exact constructed threshold surfaces.
    return np.where(abs(x-100)<=1e-11,100.,np.where(abs(x-126)<=1e-11,126.,x))
class Geometry:
    def __init__(self,g,e):
        self.g=np.asarray(g,float);self.e=e
        a=self.g*(1-e);b=self.g*(1+e)
        if e==0:
            self.v=self.g[None,:];self.mid=self.v;self.active=np.ones_like(self.v,dtype=bool);self.exact=np.ones_like(self.active)
        else:
            ev=[a,b]
            for t in (100.,126.):
                for c in (t,t*(1-e),t*(1+e)):ev.append(np.clip(np.full_like(a,c),a,b))
            ev=np.sort(np.stack(ev),axis=0);mid=ev[:-1]+(ev[1:]-ev[:-1])/2;act=ev[1:]>ev[:-1]
            self.v=np.concatenate([ev,ev[:-1],ev[1:]],axis=0);self.mid=np.concatenate([ev,mid,mid],axis=0)
            self.active=np.concatenate([np.ones_like(ev,bool),act,act],axis=0)
            self.exact=np.concatenate([np.ones_like(ev,bool),np.zeros_like(act),np.zeros_like(act)],axis=0)
        self.lo=snap(self.v/(1+e));self.hi=snap(self.v/(1-e));self.center_bin=bin_id(np.where(self.exact,snap(self.v),self.mid))
        ml=self.mid/(1+e);mh=self.mid/(1-e)
        self.parts=[]
        for j in range(3):
            ll=np.maximum(self.lo,BINS[j]);hh=np.minimum(self.hi,BINS[j+1])
            exact=(self.lo<BINS[j+1])&(self.hi>=BINS[j])&(ll<=hh)
            opened=(ml<BINS[j+1])&(mh>=BINS[j])
            self.parts.append((ll,hh,np.where(self.exact,exact,opened)))
        self._cached={}
    def basis(self,model):
        typ='log_fasting' if model=='log_fasting' else 'spline_fasting' if model=='spline_fasting' else 'affine'
        if typ not in self._cached:
            self._cached[typ]=(gbasis(self.v,typ),gbasis(self.lo,typ),gbasis(self.hi,typ),[(gbasis(l,typ),gbasis(h,typ),act) for l,h,act in self.parts])
        return self._cached[typ]
    def interval(self,model,offset,gc,qg,qs,reduce=True):
        v,lo,hi,parts=self.basis(model)
        # Offset is omitted until extrema have been computed (translation by fixed row-specific value).
        f=lambda a:np.einsum('...k,k->...',a,gc)
        center=f(v);q=qs[self.center_bin];p0=f(lo);p1=f(hi);lower=np.minimum(p0,p1);upper=np.maximum(p0,p1)
        hl=np.full_like(center,np.inf);hu=np.full_like(center,-np.inf)
        for j,(a,b,act) in enumerate(parts):
            a=f(a);b=f(b)
            hl=np.where(act,np.minimum(hl,np.minimum(a,b)-qs[j]),hl)
            hu=np.where(act,np.maximum(hu,np.maximum(a,b)+qs[j]),hu)
        if not np.all(np.isfinite(hl[self.active])&np.isfinite(hu[self.active])):raise ValueError('empty hull regime')
        pairs={'global':(center-qg,center+qg),'glucose_mondrian':(center-q,center+q),'global_envelope':(lower-qg,upper+qg),'center_bin_envelope':(lower-q,upper+q),'partition_envelope':(hl,hu)}
        if reduce:
            return {m:(np.where(self.active,l,-np.inf).max(axis=0)+offset,np.where(self.active,h,np.inf).min(axis=0)+offset) for m,(l,h) in pairs.items()}
        return {m:(l+offset,h+offset) for m,(l,h) in pairs.items()}
    @classmethod
    def reports(cls,g,e):
        o=cls.__new__(cls);o.g=np.asarray(g,float);o.e=e
        o.v=np.stack([o.g*(1+s*e) for s in (-1,0,1)])
        o.mid=o.v;o.active=np.ones_like(o.v,bool);o.exact=o.active
        o.lo=snap(o.v/(1+e));o.hi=snap(o.v/(1-e));o.center_bin=bin_id(snap(o.v));o.parts=[]
        for j in range(3):
            l=np.maximum(o.lo,BINS[j]);h=np.minimum(o.hi,BINS[j+1]);o.parts.append((l,h,(o.lo<BINS[j+1])&(o.hi>=BINS[j])&(l<=h)))
        o._cached={};return o

def run(args):
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    src=source_cohort(args.nhanes_cache);d20,_,f20=official_cohort(args.ensanut2020);d21,_,f21=cohort2021(args.ensanut2021)
    cohorts={'ENSANUT-2020':d20,'ENSANUT-2021':d21}
    source_bounds=[float(src.LBXGLU.min()),float(src.LBXGLU.max())]
    flows={'source_n':len(src),'source_glucose_range':source_bounds,'ENSANUT-2020':f20,'ENSANUT-2021':f21}
    for label,d in cohorts.items():
        flows[label]['glucose_outside_source_range']=int((~d.LBXGLU.between(*source_bounds)).sum())
    (out/'wave_flow.json').write_text(json.dumps(flows,indent=2)+'\n')
    print('cohorts',[(k,len(v)) for k,v in cohorts.items()],'source',len(src),'source glucose',source_bounds,'2021 flow',f21,flush=True)
    # Precompute event and scenario geometry and masks. Geometry depends only on reports,
    # not the fit/calibration split or target outcomes.
    prepared={}
    for label,d in cohorts.items():
        g=d.LBXGLU.to_numpy(float);age=d.RIDAGEYR.to_numpy(float);y=d.LBXGH.to_numpy(float);weight=d.survey_weight.to_numpy(float)
        mask=[np.ones(len(y),bool),age<40,(age>=40)&(age<65),age>=65]
        inside=(g>=source_bounds[0])&(g<=source_bounds[1])
        prepared[label]=dict(d=d,y=y,weight=weight,mask=mask,inside=inside,Z={m:zbasis(d,m) for m in MODELS},G={m:gbasis(g,m) for m in MODELS},
          geos={e:Geometry(g,e) for e in EPS},reports={e:Geometry.reports(g,e) for e in EPS})
    rows=[];points=[];joint=[];checks=0;coeffs=[]
    for i,seed in enumerate(range(20261001,20261001+args.splits),1):
        for model in MODELS:
            zc,gc,qg,qs=fit_model(src,seed,model)
            coeffs.append(dict(seed=seed,model=model,q_global=qg,q0=qs[0],q1=qs[1],q2=qs[2],min_glucose_slope=float(np.min(gc)),max_glucose_slope=float(np.max(gc))))
            for wave,p in prepared.items():
                d=p['d'];y=p['y'];g=d.LBXGLU.to_numpy(float);w=p['weight'];off=p['Z'][model]@zc;pred=off+p['G'][model]@gc
                refq=qs[bin_id(g)];rl=pred-refq;rh=pred+refq
                # Point metrics independent of stress and intervals.
                for group,mask in zip(GROUPS,p['mask']):
                    for weighting in ('unweighted','blood_weighted'):
                        ws=w[mask] if weighting=='blood_weighted' else None
                        points.append(dict(seed=seed,wave=wave,model=model,group=group,weighting=weighting,n=int(mask.sum()),mae=float(np.average(abs(pred-y)[mask],weights=ws)),rmse=float(np.sqrt(np.average(((pred-y)**2)[mask],weights=ws)))))
                for e in EPS:
                    co=p['geos'][e].interval(model,off,gc,qg,qs)
                    sc=p['reports'][e].interval(model,off,gc,qg,qs,reduce=False)
                    L,U=co['partition_envelope'];sl,su=sc['partition_envelope']
                    assert np.all(L<=rl+1e-8) and np.all(U>=rh-1e-8) and np.all(sl<=rl+1e-8) and np.all(su>=rh-1e-8)
                    checks+=8*len(y) # two endpoints of three scenarios and continuum
                    for method in METHODS:
                        l,h=co[method];ls,hs=sc[method];cc=(y>=l)&(y<=h);cv=(y>=ls)&(y<=hs)
                        assert not np.any(cc&~cv.all(axis=0)&(abs(y-l)>1e-8)&(abs(y-h)>1e-8))
                        width=(hs-ls).mean(axis=0);score=(hs-ls+20*np.maximum(ls-y,0)+20*np.maximum(y-hs,0)).mean(axis=0)
                        for group,mask in zip(GROUPS,p['mask']):
                            for weighting in ('unweighted','blood_weighted'):
                                ws=w[mask] if weighting=='blood_weighted' else None
                                avg=lambda a:float(np.average(a[mask],weights=ws))
                                rows.append(dict(seed=seed,wave=wave,model=model,epsilon=e,method=method,group=group,weighting=weighting,n=int(mask.sum()),coverage_continuum=avg(cc),coverage_all3=avg(cv.all(axis=0)),coverage_zero=avg(cv[1]),mean_width=avg(width),mean_interval_score=avg(score)))
                        # Additional glucose-extrapolation sensitivity, same source support range, primary unweighted.
                        if e==.05 and method in ('glucose_mondrian','partition_envelope'):
                            mask=p['inside'];rows.append(dict(seed=seed,wave=wave,model=model,epsilon=e,method=method,group='source_glucose_support',weighting='unweighted',n=int(mask.sum()),coverage_continuum=float(cc[mask].mean()),coverage_all3=float(cv.all(axis=0)[mask].mean()),coverage_zero=float(cv[1][mask].mean()),mean_width=float(width[mask].mean()),mean_interval_score=float(score[mask].mean())))
                    # Joint propagation for monotone additional coordinates (log-TG model):
                    # new monotone-transform extension of R03 separable identity.
                    if e==.05 and model=='log_fasting':
                        bmi=d.BMXBMI.to_numpy(float);tg=d.LBXTR.to_numpy(float)
                        extra=np.zeros(len(y));shrink_lo=np.zeros(len(y));shrink_hi=np.zeros(len(y))
                        for x,ep,fun in [(bmi,.02,lambda a:zc[2]*(a-30)/10),(tg,.05,lambda a:zc[3]*np.log(a/150.))]:
                            origin=fun(x);rep=np.stack([x*(1+s*ep) for s in (-1,0,1)])
                            a=fun(rep/(1+ep))-origin;b=fun(rep/(1-ep))-origin
                            ml=np.minimum(a,b);mu=np.maximum(a,b)
                            assert np.max(abs(ml.max(axis=0)))<1e-8 and np.max(abs(mu.min(axis=0)))<1e-8
                            checks+=2*len(y);extra+=(mu-ml).mean(axis=0)
                            shifts=fun(rep)-origin;shrink_lo+=shifts.max(axis=0);shrink_hi+=shifts.min(axis=0)
                        for method in ('glucose_mondrian','partition_envelope'):
                            l,h=co[method];ls,hs=sc[method];c=(y>=l)&(y<=h)
                            if method=='glucose_mondrian':cj=(y>=l+shrink_lo)&(y<=h+shrink_hi);ww=(hs-ls).mean(axis=0)
                            else:cj=c;ww=(hs-ls).mean(axis=0)+extra
                            joint.append(dict(seed=seed,wave=wave,method=method,n=len(y),coverage_g=float(c.mean()),coverage_joint=float(cj.mean()),mean_joint_width=float(ww.mean()),extra_width=float(extra.mean()) if method=='partition_envelope' else 0.))
        if i%20==0:print('completed splits',i,flush=True)
    d=pd.DataFrame(rows);p=pd.DataFrame(points);j=pd.DataFrame(joint);c=pd.DataFrame(coeffs)
    d.to_csv(out/'split_metrics.csv',index=False);p.to_csv(out/'point_splits.csv',index=False);j.to_csv(out/'joint_splits.csv',index=False);c.to_csv(out/'fit_checks.csv',index=False)
    keys=['wave','model','epsilon','method','group','weighting'];cols=['n','coverage_continuum','coverage_all3','coverage_zero','mean_width','mean_interval_score']
    a=d.groupby(keys)[cols].mean().reset_index();a.to_csv(out/'r04_aggregate.csv',index=False,float_format='%.9f')
    p.groupby(['wave','model','group','weighting'])[['n','mae','rmse']].mean().reset_index().to_csv(out/'r04_point.csv',index=False,float_format='%.9f')
    sg=d[d.group.isin(GROUPS[1:])].groupby(['seed','wave','model','epsilon','method','weighting']).coverage_continuum.min().reset_index()
    sg.groupby(['wave','model','epsilon','method','weighting']).coverage_continuum.agg(['mean',lambda x:x.quantile(.025),lambda x:x.quantile(.975)]).set_axis(['min_mean','min_p025','min_p975'],axis=1).reset_index().to_csv(out/'r04_subgroup.csv',index=False,float_format='%.9f')
    j.groupby(['wave','method'])[['n','coverage_g','coverage_joint','mean_joint_width','extra_width']].mean().reset_index().to_csv(out/'r04_joint.csv',index=False,float_format='%.9f')
    # Worst wave x age within each split; not pooled and not population inference.
    wa=sg.groupby(['seed','model','epsilon','method','weighting']).coverage_continuum.min().reset_index()
    wa.groupby(['model','epsilon','method','weighting']).coverage_continuum.agg(['mean',lambda x:x.quantile(.025),lambda x:x.quantile(.975)]).set_axis(['min_wave_age_mean','p025','p975'],axis=1).reset_index().to_csv(out/'r04_worst_wave_age.csv',index=False,float_format='%.9f')
    s=d.query("epsilon==.05 and method=='partition_envelope' and group=='all' and weighting=='unweighted'").merge(p.query("group=='all' and weighting=='unweighted'"),on=['seed','wave','model','group','weighting'],validate='one_to_one')
    pairs=[]
    for wave in cohorts:
        w=s[s.wave==wave].pivot(index='seed',columns='model',values=['coverage_continuum','mean_width','mean_interval_score','mae','rmse'])
        for m in ('affine_full','log_fasting','spline_fasting'):
            for met in ['coverage_continuum','mean_width','mean_interval_score','mae','rmse']:
                diff=w[met][m]-w[met]['affine_fasting']
                pairs.append(dict(wave=wave,comparison=m+'_minus_affine_fasting',metric=met,mean=diff.mean(),p025=diff.quantile(.025),p975=diff.quantile(.975),positive_fraction=(diff>0).mean()))
    pd.DataFrame(pairs).to_csv(out/'r04_paired.csv',index=False,float_format='%.9f')
    qc={'source_splits':args.splits,'models':len(MODELS),'waves':len(cohorts),'metric_rows':len(d),'point_rows':len(p),'joint_rows':len(j),'scalar_endpoint_inclusion_checks':checks,'all_spline_glucose_slopes_nonnegative':bool((c[c.model=='spline_fasting'].min_glucose_slope>=0).all())}
    (out/'r04_checks.json').write_text(json.dumps(qc,indent=2)+'\n');print(qc,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for arg in ('nhanes-cache','ensanut2020','ensanut2021','out'):p.add_argument('--'+arg,required=True)
    p.add_argument('--splits',type=int,default=200);run(p.parse_args())
