"""Independent rational-arithmetic scalar oracle for continuous reported-value intersection."""
import unittest
from fractions import Fraction as F
import numpy as np
from external_audit import continuum
from audit import METHODS
T=(F(100),F(126))
def j(v): return int(v>=T[0])+int(v>=T[1])
def scalar(g,e,a,b,qg,qs):
    low=g*(1-e);high=g*(1+e)
    ev=sorted(set([low,high]+[min(high,max(low,t*c)) for t in T for c in (1,1-e,1+e)]))
    out={m:[] for m in METHODS}
    def add(x,mid):
        lo=x/(1+e);hi=x/(1-e);p=a+b*x;q=qs[j(mid)]
        p0,p1=sorted((a+b*lo,a+b*hi))
        ml=mid/(1+e);mh=mid/(1-e)
        entries=[]
        for k,(s,t) in enumerate(((None,T[0]),(T[0],T[1]),(T[1],None))):
            if (t is None or ml<t) and (s is None or mh>=s):
                left=lo if s is None else max(s,lo)
                right=hi if t is None else min(t,hi)
                i,z=sorted((a+b*left,a+b*right))
                entries.append((i-qs[k],z+qs[k]))
        vals=[(p-qg,p+qg),(p-q,p+q),(p0-qg,p1+qg),(p0-q,p1+q),(min(r[0] for r in entries),max(r[1] for r in entries))]
        for m,r in zip(METHODS,vals):out[m].append(r)
    for x in ev:add(x,x)
    for x,z in zip(ev,ev[1:]):
        mid=(x+z)/2;add(x,mid);add(z,mid)
    return {m:(max(r[0] for r in es),min(r[1] for r in es)) for m,es in out.items()}
class RationalOracle(unittest.TestCase):
    def test_600_scalar_cases(self):
        rng=np.random.default_rng(741)
        for idx in range(600):
            g=F(int(rng.integers(500,2600)),10) if idx%5 else [F(100),F(126),F(100,1)/F(95,100),F(126,1)/F(105,100)][idx%4]
            e=[F(0),F(2,100),F(5,100),F(1,10)][idx%4]
            a=F(int(rng.integers(-100,300)),100)
            b=F(int(rng.integers(-5,6)),100)
            qg=F(int(rng.integers(1,100)),100);qs=[F(int(v),100) for v in rng.integers(1,250,3)]
            z=scalar(g,e,a,b,qg,qs)
            v=continuum(np.array([float(a)]),float(b),np.array([float(g)]),float(qg),np.array([float(q) for q in qs]),float(e))
            for m in METHODS:
                np.testing.assert_allclose([v[m][0][0],v[m][1][0]],list(map(float,z[m])),rtol=0,atol=1e-9,err_msg=f'{idx} {m}')
if __name__=='__main__':unittest.main()
