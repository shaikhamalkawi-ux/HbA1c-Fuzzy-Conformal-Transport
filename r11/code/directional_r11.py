"""Exact directional stability events for finite affine bands.
Each cell: (lo,hi,lo_closed,hi_closed,eligible,mL,cL,mU,cU).
All calibration fixed. Finite closed support, positive reports; endpoint flags matter.
"""
import numpy as np
from decision_r10 import singleton,mask_interval
from audit_r05 import build

def cells_for(d,model,params):
    band,off,_=build(d,model,params)
    if model=='tree_cqr':
        return [(l,u,lc,uc,band.z[i],0,L,0,U) for l,u,lc,uc,i,L,U in band.cells]
    if model=='affine_fasting':
        s=float(params[1][0])/100
        return [(l,u,lc,uc,True,s,off-band.q[j],s,off+band.q[j]) for l,u,lc,uc,j,_,_ in band.cells]
    raise ValueError(model)

def active_interval(L,U,l,u,lc,uc):
    x=np.maximum(L,l);z=np.minimum(U,u)
    return (x<z)|((x==z)&((x>l)|lc)&((x<u)|uc)&(x>0))

def image(cells,v,a,b,t=(5.7,6.5)):
    L=v/(1+b);U=v/(1-a);mask=np.zeros(len(v),np.uint8)
    for l,u,lc,uc,ok,ml,cl,mu,cu in cells:
        active=ok&active_interval(L,U,l,u,lc,uc)
        x=np.where(active,np.maximum(L,l),1);z=np.where(active,np.minimum(U,u),1)
        lo=np.minimum(ml*x+cl,ml*z+cl);hi=np.maximum(mu*x+cu,mu*z+cu)
        mask[active]|=mask_interval(lo,hi,t)[active]
    return mask

def critical(cells,v,t=(5.7,6.5)):
    v=np.asarray(v,float);base=image(cells,v,0,0,t)
    good=singleton(base); low=np.select([base==2,base==4],t,default=-np.inf)
    high=np.select([base==1,base==2],t,default=np.inf)
    result=[]
    for right in (True,False):
        best=np.full(len(v),np.inf);att=np.zeros(len(v),bool)
        for l,u,lc,uc,ok,ml,cl,mu,cu in cells:
            kl=np.maximum(l,v) if right else np.full(len(v),l)
            ku=np.full(len(v),u) if right else np.minimum(u,v)
            alive=good&ok&active_interval(kl,ku,l,u,lc,uc)
            for m,c,threshold,strict in ((ml,cl,low,True),(mu,cu,high,False)):
                # lower failure f<cut; upper failure f>=cut.
                possible=alive&np.isfinite(threshold)
                bl=kl.copy();bu=ku.copy();bc1=np.ones(len(v),bool);bc2=bc1.copy()
                if m==0:
                    possible&=(c<threshold if strict else c>=threshold)
                else:
                    root=(threshold-c)/m
                    is_lower=(m<0) if strict else (m>0)
                    if is_lower:
                        bc1=np.where(root>=bl,not strict,True);bl=np.maximum(bl,root)
                    else:
                        bc2=np.where(root<=bu,not strict,True);bu=np.minimum(bu,root)
                possible&=(bl<bu)|((bl==bu)&bc1&bc2)
                p=bl if right else bu
                possible&=np.isfinite(p)&(p>0)
                with np.errstate(divide='ignore',invalid='ignore'):
                    r=1-v/p if right else v/p-1
                r=np.where(possible,np.maximum(0,r),np.inf)
                # The witness can be a limit on the original open cell. The cell
                # must actually intersect the one-sided support at the event.
                exact=(bc1 if right else bc2)&active_interval(np.minimum(v,p),np.maximum(v,p),l,u,lc,uc)&possible
                better=possible&(r<best);tie=possible&(r==best)
                att[better]=exact[better];att[tie]|=exact[tie];best=np.minimum(best,r)
        result.extend([best,att])
    return base,*result

def safe(cert,a,b):
    base,ar,at,br,bt=cert
    return singleton(base)&((a<ar)|((a==ar)&~at))&((b<br)|((b==br)&~bt))
