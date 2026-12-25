"""Independent finite enumeration, analytic nonmonotone and design checks."""
import unittest
from fractions import Fraction as F
import numpy as np,pandas as pd
from certified_bands_r05 import Leaf,TreeBand,AdditiveBand
from nonlinear_audit import Geometry
from nhanesL_r05 import taylor_domain

def oracle(g,e,support,leaves,q):
    # Independent rational oracle: do not use production cells, report_events, or reducers.
    bins=[(F(0),F(100)),(F(100),F(126)),(F(126),F(10000))]
    events=set([g*(1-e),g*(1+e)])
    for l,u,_,_ in leaves:
        for x in [l,u,F(100),F(126)]:
            for t in (x*(1-support),x*(1+support)):
                if min(events)<=t<=max(events):events.add(t)
    events=sorted(events)
    reps=events+[(a+b)/2 for a,b in zip(events[:-1],events[1:])]
    out=[]
    for v in reps:
        a=v/(1+support);b=v/(1-support);candidate=[]
        for l,u,yl,yu in leaves:
            for j,(bl,bu) in enumerate(bins):
                # Exact existence across leaf (l,u] and bin [bl,bu); no shared endpoint ambiguity.
                x=max(a,l,bl);z=min(b,u,bu)
                if x<z or (x==z and l<x<=u and bl<=x<bu and a<=x<=b):
                    candidate.append((yl-q[j],yu+q[j]))
        assert candidate
        out.append((min(t[0] for t in candidate),max(t[1] for t in candidate)))
    return float(max(t[0] for t in out)),float(min(t[1] for t in out))
class TestR05(unittest.TestCase):
    def test_tree_rational(self):
        raw=[(F(0),F(100),F(0),F(1)),(F(100),F(126),F(10),F(11)),(F(126),F(10000),F(20),F(21))]
        leaves=[Leaf(float(l),float(u),(),float(a),float(b),float((a+b)/2)) for l,u,a,b in raw]
        q=[F(1,5),F(1,2),F(1,4)]
        count=0
        for g in [F(90),F(99),F(100),F(101),F(110),F(120),F(126),F(130),F(150)]:
            X=np.zeros((1,5));X[0,2]=float(g);band=TreeBand(leaves,np.array([float(x) for x in q]),X)
            for e in [F(0),F(1,50),F(1,20),F(1,10)]:
                for k in [F(0),e]:
                    a,b=band.reduce(X[:,2],float(e),float(k));r=oracle(g,e,k,raw,q)
                    self.assertAlmostEqual(a[0],r[0],places=12);self.assertAlmostEqual(b[0],r[1],places=12);count+=2
        self.assertEqual(count,144)
    def test_empty_and_boundary(self):
        X=np.array([[50,30,100,150,11]],float)
        leaves=[Leaf(0,100,(),0,1,.5),Leaf(100,np.inf,(),3,4,3.5)]
        b=TreeBand(leaves,np.zeros(3),X)
        l,u=b.reduce(X[:,2],.05,0);self.assertGreater(l[0],u[0])
        l,u=b.reduce(X[:,2],.05,.05);self.assertLessEqual(l[0],u[0])
        l,u=b.evaluate(100.,0);self.assertEqual((l[0],u[0]),(0,1))
        l,u=b.evaluate(100.,0,1);self.assertEqual((l[0],u[0]),(3,4))
    def test_nonmonotone_crossing(self):
        b=AdditiveBand(lambda g:1-np.abs(g-100)/100,np.zeros(3),[100.],pwl=True)
        l,u=b.reduce(np.array([100.]),.1,.1)
        self.assertAlmostEqual(l[0],.9,places=12);self.assertAlmostEqual(u[0],1.,places=12)
        self.assertTrue(any(abs(v-99)<1e-8 for v,_,_ in b.crossings(.1)))
    def test_monotone_vs_prior_geometry(self):
        rng=np.random.default_rng(20261225);g=np.r_[rng.uniform(30,300,200),100.,126.,95.,105.,119.7,132.3];q=np.array([.3,.7,1.2])
        for model,c,h in [('affine_fasting',np.array([.75]),lambda x:.75*x/100),('log_fasting',np.array([.7]),lambda x:.7*np.log(x/100))]:
            b=AdditiveBand(h,q)
            for e in [0,.02,.05,.10]:
                r=Geometry(g,e).interval(model,np.zeros(len(g)),c,1.,q)
                for method,s in [('partition_envelope',e),('glucose_mondrian',0)]:
                    x=b.reduce(g,e,s)
                    np.testing.assert_allclose(x[0],r[method][0],atol=1e-9,rtol=0)
                    np.testing.assert_allclose(x[1],r[method][1],atol=1e-9,rtol=0)
    def test_design_hand_calculation(self):
        design=pd.DataFrame(dict(SEQN=[1,2,3,4,5,6],SDMVSTRA=[1,1,2,2,3,3],SDMVPSU=[1,2,1,2,1,2],WTSAF2YR=[1]*6))
        d=design.iloc[:4].copy();d['survey_weight']=1.
        r=taylor_domain(d,design,np.array([0.,1.,0.,1.]),np.ones(4,bool))
        self.assertAlmostEqual(r['estimate'],.5)
        self.assertAlmostEqual(r['se'],np.sqrt(.125));self.assertEqual(r['df'],3)
if __name__=='__main__':unittest.main()
