import unittest
from fractions import Fraction as F
import numpy as np
from certified_bands_r05 import Leaf,TreeBand,AdditiveBand
from test_r05 import oracle

class TestExtra(unittest.TestCase):
    def test_random_leaf_enumeration(self):
        rng=np.random.default_rng(20261225);count=0
        for _ in range(120):
            edges=[0]+sorted(set([int(rng.integers(70,150)),100,126,int(rng.integers(80,160))]))+[10000]
            raw=[]
            for a,b in zip(edges[:-1],edges[1:]):
                x=F(int(rng.integers(-20,40)),10);y=x+F(int(rng.integers(1,20)),10)
                raw.append((F(a),F(b),x,y))
            leaves=[Leaf(float(l),float(u),(),float(a),float(b),float((a+b)/2)) for l,u,a,b in raw]
            q=[F(int(rng.integers(1,6)),10) for j in range(3)]
            g=F(int(rng.integers(80,150)));X=np.zeros((1,5));X[0,2]=float(g)
            band=TreeBand(leaves,np.array([float(x) for x in q]),X)
            for e in [F(0),F(1,50),F(1,20),F(1,10)]:
                for k in [F(0),e]:
                    a,b=band.reduce(X[:,2],float(e),float(k));r=oracle(g,e,k,raw,q)
                    self.assertAlmostEqual(a[0],r[0],places=10);self.assertAlmostEqual(b[0],r[1],places=10);count+=2
        self.assertEqual(count,1920)
    def test_non_glucose_branch(self):
        leaves=[Leaf(0,100,((0,40.,True),),0,1,.5),Leaf(100,np.inf,((0,40.,True),),3,4,3.5),Leaf(0,np.inf,((0,40.,False),),5,6,5.5)]
        X=np.array([[40,30,100,150,11],[41,30,100,150,11]],float)
        b=TreeBand(leaves,np.zeros(3),X);l,u=b.reduce(X[:,2],.05,0.)
        self.assertTrue(l[0]>u[0]);self.assertEqual((l[1],u[1]),(5.,6.))
        l,u=b.reduce(X[:,2],.05,.05);self.assertTrue(np.all(l<=u));self.assertEqual((l[1],u[1]),(5.,6.))
    def test_dense_grid_does_not_overstate_certificate(self):
        # Independent dense grid is only a lower-bound/upper-bound oracle, not the exact algorithm.
        rng=np.random.default_rng(99)
        for _ in range(12):
            k=np.array([85.,100.,126.,180.,250.]);coef=rng.normal(0,.03,len(k)+1)
            h=lambda x:coef[0]*np.asarray(x)+sum(c*np.maximum(np.asarray(x)-t,0) for c,t in zip(coef[1:],k))
            q=np.array([.2,.4,.6]);b=AdditiveBand(h,q,k,pwl=True);g=np.array([85.,99.,100.,110.,126.,143.,250.])
            l,u=b.reduce(g,.05,.05)
            reports=g[None,:]*np.linspace(.95,1.05,3001)[:,None]
            # independently enumerate segment endpoint candidates for each grid report
            low=np.full_like(reports,np.inf);high=np.full_like(reports,-np.inf)
            for j,(bl,bu) in enumerate(zip([0.,100.,126.],[100.,126.,np.inf])):
                a=np.maximum(reports/1.05,bl);z=np.minimum(reports/.95,bu);mask=(a<=z)&(a<bu)
                L=np.minimum(h(a),h(z));U=np.maximum(h(a),h(z))
                for t in k:
                    m=(a<=t)&(t<=z)
                    L=np.where(m,np.minimum(L,h(t)),L);U=np.where(m,np.maximum(U,h(t)),U)
                low=np.where(mask,np.minimum(low,L-q[j]),low);high=np.where(mask,np.maximum(high,U+q[j]),high)
            # Intersection over dense grid cannot be narrower than exact continuum.
            self.assertTrue(np.all(l>=low.max(axis=0)-1e-8))
            self.assertTrue(np.all(u<=high.min(axis=0)+1e-8))
if __name__=='__main__':unittest.main()
