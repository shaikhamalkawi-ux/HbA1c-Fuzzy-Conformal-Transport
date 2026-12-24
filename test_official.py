"""Independent algebra/numerical checks for additional rectangular support."""
import unittest
import numpy as np
from audit import intervals
from external_audit import continuum
from official_audit import FEATURES,fit_model
import pandas as pd
class RectangularTests(unittest.TestCase):
    def test_rectangle_corner_extrema(self):
        rng=np.random.default_rng(123)
        for _ in range(100):
            z=rng.uniform(1,200,size=2);e=rng.uniform(.01,.2,size=2);b=rng.uniform(-2,2,size=2)
            reports=[np.linspace(z[i]*(1-e[i]),z[i]*(1+e[i]),21) for i in range(2)]
            mm=[];MM=[]
            for r in reports[0]:
                for s in reports[1]:
                    v=np.array([r,s]);a=b*v/(1+e);c=b*v/(1-e)
                    corners=[(b*np.array([u,w])).sum() for u in (r/(1+e[0]),r/(1-e[0])) for w in (s/(1+e[1]),s/(1-e[1]))]
                    self.assertAlmostEqual(min(corners),np.minimum(a,c).sum(),places=10)
                    self.assertAlmostEqual(max(corners),np.maximum(a,c).sum(),places=10)
                    mm.append(min(corners));MM.append(max(corners))
            self.assertAlmostEqual(max(mm),b@z,places=10)
            self.assertAlmostEqual(min(MM),b@z,places=10)
    def test_nominal_shrink(self):
        rng=np.random.default_rng(321)
        for _ in range(100):
            z=rng.uniform(1,100,2);e=np.array([.02,.05]);b=rng.uniform(-2,2,2)
            c=np.array([b@(z*(1+e*np.array([i,j]))) for i in (-1,1) for j in (-1,1)])
            self.assertAlmostEqual(c.max(),b@z+(abs(b)*z*e).sum(),places=10)
            self.assertAlmostEqual(c.min(),b@z-(abs(b)*z*e).sum(),places=10)
    def test_integer_glucose_boundary(self):
        g=np.array([95,99,100,101,120,125,126,127,132],dtype=float)
        for slope in (-.07,0,.07):
            off=np.zeros(len(g));qs=np.array([.4,1.2,.7]);qg=.8
            ref=intervals(off,slope,g,qg,qs,0)['glucose_mondrian']
            l,h=continuum(off,slope,g,qg,qs,.05)['partition_envelope']
            self.assertTrue(np.all(l<=ref[0]+1e-9));self.assertTrue(np.all(h>=ref[1]-1e-9))
if __name__=='__main__':unittest.main()
