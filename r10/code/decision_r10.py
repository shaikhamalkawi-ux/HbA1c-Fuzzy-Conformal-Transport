"""Exact ordinal image, report activation infima and residual two-interval benchmark.
All output is aggregate; thresholds are analysis categories, not diagnoses."""
import numpy as np

def mask_interval(lo,hi,t=(5.7,6.5)):
    lo,hi=np.asarray(lo),np.asarray(hi)
    return ((lo<t[0]).astype(np.uint8)|((hi>=t[0])&(lo<t[1])).astype(np.uint8)*2|(hi>=t[1]).astype(np.uint8)*4)
def singleton(m): return np.isin(m,[1,2,4])
def label(y,t=(5.7,6.5)): return 1 << np.digitize(y,t)
def popcount(m):return ((m&1)>0).astype(int)+((m&2)>0).astype(int)+((m&4)>0).astype(int)
def metrics(y,m,h,hit,lo,hi,t=(5.7,6.5)):
    truth=label(y,t);issued=singleton(m);correct=(m&truth)>0
    wrong=issued&~correct
    assert not np.any(wrong&hit)
    assert not np.any(m&~h)
    assert np.array_equal(issued,singleton(h))
    return dict(coverage=np.mean(hit),category_coverage=np.mean(correct),singleton=np.mean(issued),joint_wrong=np.mean(wrong),wrong_given_singleton=wrong.sum()/issued.sum() if issued.any() else np.nan,mean_categories=np.mean(popcount(m)),hull_extra=np.mean(h!=m),width=np.mean(hi-lo))
def activation(v,l,u,lc,uc):
    """Infimum for symmetric relative support intersecting a nonempty interval.
    Returned flag says whether infimum is attained; positive v."""
    v=np.asarray(v,float);r=np.zeros_like(v)
    above=v>u;below=v<l
    if np.isfinite(u):r[above]=v[above]/u-1
    if l>0:r[below]=1-v[below]/l
    attained=np.where((v>=u)&np.isfinite(u),uc,np.where(v<=l,lc,True))
    return r,attained
def tree_image(band,v,a,b,y=None,t=(5.7,6.5)):
    v=np.asarray(v);L=v/(1+b);U=v/(1-a)
    m=np.zeros(len(v),np.uint8);lo=np.full(len(v),np.inf);hi=-lo.copy(); hit=np.zeros(len(v),bool)
    for l,u,lc,uc,i,lower,upper in band.cells:
        active=band.z[i]&((U>l)|((U==l)&lc))&((L<u)|((L==u)&uc))
        m[active]|=mask_interval(lower,upper,t)
        lo[active]=np.minimum(lo[active],lower);hi[active]=np.maximum(hi[active],upper)
        if y is not None:hit|=active&(y>=lower)&(y<=upper)
    assert (m>0).all()
    return m,mask_interval(lo,hi,t),hit,lo,hi
def tree_critical(band,v,t=(5.7,6.5)):
    base=tree_image(band,v,0,0,t=t)[0]; eligible=singleton(base)
    crit=np.full(len(v),np.inf);att=np.zeros(len(v),bool)
    for l,u,lc,uc,i,lower,upper in band.cells:
        different=band.z[i]&eligible&((mask_interval(lower,upper,t)&~base)>0)
        r,at=activation(v,l,u,lc,uc)
        better=different&(r<crit);same=different&(r==crit)
        att[better]=at[better];att[same]|=at[same];crit[better]=r[better]
    return base,crit,att
def shortest_two(z,m):
    """Exactly minimize total length of <=2 empirical intervals containing >=m observations.
    Enumerate counts and cut; prefix/suffix sliding minima are exact."""
    z=np.sort(np.asarray(z,float));n=len(z);assert 1<=m<=n
    widths=z[m-1:]-z[:n-m+1];j=np.argmin(widths);best=(float(widths[j]),[(z[j],z[j+m-1])])
    for c in range(1,m):
        d=m-c;w=z[c-1:]-z[:n-c+1];w2=z[d-1:]-z[:n-d+1]
        p=np.minimum.accumulate(w);s=np.minimum.accumulate(w2[::-1])[::-1]
        cuts=np.arange(c,n-d+1);cost=p[cuts-c]+s[cuts]
        j=np.argmin(cost)
        if cost[j]<best[0]:
            k=cuts[j];i=np.argmin(w[:k-c+1]);j=k+np.argmin(w2[k:])
            best=(float(cost.min()),[(z[i],z[i+c-1]),(z[j],z[j+d-1])])
    return np.asarray(best[1])
def dp_predict(p,intervals,y,q,t=(5.7,6.5)):
    m=np.zeros(len(p),np.uint8);hit=np.zeros(len(p),bool)
    for l,u in intervals:
        a=p+l-q;b=p+u+q;m|=mask_interval(a,b,t);hit|=(y>=a)&(y<=b)
    lo=p+intervals[0,0]-q;hi=p+intervals[-1,1]+q
    return m,mask_interval(lo,hi,t),hit,lo,hi
def distance(z,intervals):
    return np.min([np.maximum(np.maximum(l-z,z-u),0) for l,u in intervals],axis=0)
