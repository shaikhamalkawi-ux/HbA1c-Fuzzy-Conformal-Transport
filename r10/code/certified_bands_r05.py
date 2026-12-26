"""Exact report-domain intersection for finite monotone/PWL/tree cells.
Intervals at endpoints and one-sided limits are distinct. No grid used in certificate.
"""
from dataclasses import dataclass
import numpy as np
from nonlinear_audit import gbasis,zbasis,source_split,fit_model
from audit import quantile,bin_id
from sklearn.tree import DecisionTreeRegressor

def active(v,lo,hi,lc,uc,e,side=0):
    a=lo*(1-e); b=hi*(1+e)
    return ((v>a)|((v==a)&((side>0)|((side==0)&lc)))) & ((v<b)|((v==b)&((side<0)|((side==0)&uc))))
def report_events(cells,e,clipping=False):
    out=set()
    for c in cells:
        l,u=c[:2]
        for x in (l,u):
            if np.isfinite(x) and x>0:
                out.add(x*(1-e));out.add(x*(1+e))
    return sorted(out)
def intersection(evaluate,events,g,e,extra=()):
    # evaluate routine returns lower/upper, with scalar event or vector of reports.
    a=g*(1-e);b=g*(1+e)
    l0,u0=evaluate(a,0)
    if e==0:return l0,u0
    l1,u1=evaluate(b,0);lo=np.maximum(l0,l1);hi=np.minimum(u0,u1)
    for t in events:
        for side in (-1,0,1):
            if side==0:m=(a<=t)&(t<=b)
            elif side<0:m=(a<t)&(t<=b)
            else:m=(a<=t)&(t<b)
            if not m.any():continue
            l,h=evaluate(t,side)
            lo=np.where(m,np.maximum(lo,l),lo);hi=np.where(m,np.minimum(hi,h),hi)
    for t,l,h in extra:
        m=(a<=t)&(t<=b)
        lo=np.where(m,np.maximum(lo,l),lo);hi=np.where(m,np.minimum(hi,h),hi)
    return lo,hi

class AdditiveBand:
    def __init__(self,h,q,knots=(),pwl=False):
        self.h=h;self.q=np.asarray(q);self.pwl=pwl
        edges=sorted(set([0.,100.,126.,np.inf]+list(knots)))
        self.cells=[]
        for l,u in zip(edges[:-1],edges[1:]):
            mid=(l+u)/2 if np.isfinite(u) else l+1
            j=int(bin_id(mid))
            if pwl:
                slope=float((h(l+1e-3)-h(l))/1e-3) if u-l>1e-3 else float((h(mid)-h(l))/(mid-l))
                # stable slope evaluated over a long within-cell step where possible.
                step=min(1.,(u-l)/2) if np.isfinite(u) else 1.
                slope=float((h(l+step)-h(l))/step);inter=float(h(l)-slope*l)
            else:slope=inter=0.
            self.cells.append((l,u,l>0,False,j,slope,inter))
    def evaluate(self,v,e,side=0):
        v=np.asarray(v,dtype=float)
        if e==0 and side==0:
            f=self.h(v);q=self.q[bin_id(v)];return f-q,f+q
        lo=np.full(v.shape,np.inf);hi=np.full(v.shape,-np.inf)
        for l,u,lc,uc,j,s,c in self.cells:
            m=active(v,l,u,lc,uc,e,side)
            if not np.any(m):continue
            a=np.maximum(l,v/(1+e));b=np.minimum(u,v/(1-e))
            # When rounding affects a constructed event, clamp both endpoints to the cell closure.
            a=np.minimum(a,u);b=np.maximum(b,l)
            if self.pwl:fa=s*a+c;fb=s*b+c
            else:
                # log(0) not evaluated on active positive support.
                fa=self.h(np.where(m,a,1.));fb=self.h(np.where(m,b,1.))
            lo=np.where(m,np.minimum(lo,np.minimum(fa,fb)-self.q[j]),lo)
            hi=np.where(m,np.maximum(hi,np.maximum(fa,fb)+self.q[j]),hi)
        if not np.all(np.isfinite(lo)&np.isfinite(hi)):raise AssertionError('no active additive cell')
        return lo,hi
    def crossings(self,e):
        if not self.pwl or e==0:return []
        ev=[0.]+report_events(self.cells,e)+[np.inf];out=[]
        # In a structural regime each candidate endpoint is affine in v.
        # Lower=min(lines-q), upper=max(lines+q). Extremizers can change at pairwise crossings.
        for L,U in zip(ev[:-1],ev[1:]):
            mid=L+(U-L)/2 if np.isfinite(U) else L+1
            lower=[];upper=[]
            for l,u,lc,uc,j,s,c in self.cells:
                if not active(mid,l,u,lc,uc,e):continue
                p=(0.,s*l+c) if mid/(1+e)<l else (s/(1+e),c)
                r=(0.,s*u+c) if mid/(1-e)>u else (s/(1-e),c)
                lower.extend([(p[0],p[1]-self.q[j]),(r[0],r[1]-self.q[j])])
                upper.extend([(p[0],p[1]+self.q[j]),(r[0],r[1]+self.q[j])])
            for lines in (lower,upper):
                for i,(a,b) in enumerate(lines):
                    for c,d in lines[i+1:]:
                        if abs(a-c)<1e-15:continue
                        t=(d-b)/(a-c)
                        if L<t<U and np.isfinite(t):
                            out.append((t,min(s*t+c for s,c in lower),max(s*t+c for s,c in upper)))
        return out
    def reduce(self,g,e,support):
        return intersection(lambda v,side:self.evaluate(v,support,side),report_events(self.cells,support),g,e,self.crossings(support))

FEATURES=['RIDAGEYR','BMXBMI','LBXGLU','LBXTR','fasting_hours']
GAM_KNOTS=np.array([85.,100.,126.,180.,250.])
def gam_g(g):
    g=np.asarray(g,float)
    return np.stack([g/100]+[np.maximum(g-k,0)/100 for k in GAM_KNOTS],axis=-1)
def gam_z(d):
    a=(d.RIDAGEYR.to_numpy(float)-50)/20;b=(d.BMXBMI.to_numpy(float)-30)/10;t=np.log(d.LBXTR.to_numpy(float)/150);f=(d.fasting_hours.to_numpy(float)-11)/4
    return np.column_stack([np.ones(len(d)),a,b,t,f,np.maximum(a+.5,0),np.maximum(a-.75,0),np.maximum(b+.5,0),np.maximum(b,0),np.maximum(t,0),np.maximum(f,0)])
def fit_gam(d,seed):
    fi,ca=source_split(d,seed);Z=gam_z(d);g=d.LBXGLU.to_numpy(float);G=gam_g(g);y=d.LBXGH.to_numpy(float);X=np.column_stack([Z,G])
    pen=np.eye(X.shape[1])*.5;pen[0,0]=0
    coef=np.linalg.solve(X[fi].T@X[fi]+pen,X[fi].T@y[fi])
    r=np.abs(y[ca]-X[ca]@coef);j=bin_id(g[ca])
    return coef[:Z.shape[1]],coef[Z.shape[1]:],np.array([quantile(r[j==k]) for k in range(3)])

@dataclass
class Leaf:
    lo:float
    hi:float
    conditions:tuple
    qlo:float
    qhi:float
    median:float

def leaf_structure(tree,x,y):
    t=tree.tree_;leaves=[]
    def walk(i,l,u,cond,mask):
        if t.children_left[i]<0:
            a=y[mask];assert len(a)>0
            qlo,med,qhi=np.quantile(a,[.05,.5,.95],method='linear')
            leaves.append(Leaf(l,u,tuple(cond),float(qlo),float(qhi),float(med)));return
        f=int(t.feature[i]);s=float(t.threshold[i]);left=x[:,f]<=s
        if f==2:
            walk(t.children_left[i],l,min(u,s),cond,mask&left)
            walk(t.children_right[i],max(l,s),u,cond,mask&~left)
        else:
            walk(t.children_left[i],l,u,cond+[(f,s,True)],mask&left)
            walk(t.children_right[i],l,u,cond+[(f,s,False)],mask&~left)
    walk(0,0.,np.inf,[],np.ones(len(x),bool));return leaves

def z_valid(leaves,x):
    z=[]
    for a in leaves:
        m=np.ones(len(x),bool)
        for k,t,left in a.conditions:m &= (x[:,k]<=t) if left else (x[:,k]>t)
        z.append(m)
    return np.stack(z)
def clean_leaf(leaves,x,z=None):
    if z is None:z=z_valid(leaves,x)
    g=x[:,2];mask=np.stack([(g>a.lo)&(g<=a.hi) for a in leaves])&z
    assert np.all(mask.sum(axis=0)==1),'leaf partition not unique'
    return np.argmax(mask,axis=0)
def fit_tree(d,seed):
    fi,ca=source_split(d,seed);x=d[FEATURES].to_numpy(float);y=d.LBXGH.to_numpy(float)
    tree=DecisionTreeRegressor(max_depth=5,min_samples_leaf=40,random_state=int(seed)).fit(x[fi],y[fi])
    leaves=leaf_structure(tree,x[fi],y[fi]);ix=clean_leaf(leaves,x[ca])
    a=np.array([v.qlo for v in leaves])[ix];b=np.array([v.qhi for v in leaves])[ix]
    r=np.maximum(a-y[ca],y[ca]-b);j=bin_id(x[ca,2])
    q=np.maximum(0,[quantile(r[j==k]) for k in range(3)])
    return leaves,np.asarray(q)

class TreeBand:
    def __init__(self,leaves,q,x):
        self.leaves=leaves;self.z=z_valid(leaves,x);self.x=x;self.cells=[]
        patterns,inv=np.unique(self.z.T,axis=0,return_inverse=True);self.zpatterns=patterns.T;self.inv=inv
        for i,a in enumerate(leaves):
            for j,(l,u) in enumerate(zip([0.,100.,126.],[100.,126.,np.inf])):
                lo=max(l,a.lo);hi=min(u,a.hi)
                lc=(lo>0 and lo>a.lo);uc=hi<u and np.isfinite(hi)
                if lo<hi or (lo==hi and lc and uc):
                    self.cells.append((lo,hi,lc,uc,i,a.qlo-q[j],a.qhi+q[j]))
        self.q=q
        self.ix=clean_leaf(leaves,x,self.z)
        self.pred=np.array([v.median for v in leaves])[self.ix]
    def evaluate(self,v,e,side=0):
        v=np.asarray(v,float);scalar=v.ndim==0
        z=self.zpatterns if scalar else self.z
        n=z.shape[1]
        lo=np.full(n,np.inf);hi=np.full(n,-np.inf)
        for l,u,lc,uc,i,a,b in self.cells:
            m=active(v,l,u,lc,uc,e,side)
            if not np.any(m):continue
            m=m&z[i]
            lo=np.where(m,np.minimum(lo,a),lo);hi=np.where(m,np.maximum(hi,b),hi)
        assert np.all(np.isfinite(lo)&np.isfinite(hi)),'no active tree leaf'
        return (lo[self.inv],hi[self.inv]) if scalar else (lo,hi)
    def reduce(self,g,e,support):
        return intersection(lambda v,side:self.evaluate(v,support,side),report_events(self.cells,support),g,e)
