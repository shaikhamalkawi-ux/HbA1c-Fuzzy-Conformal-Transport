import unittest
import numpy as np
from audit import METHODS, intervals
from external_audit import continuum, exact_at
class TestContinuum(unittest.TestCase):
    def test_random_dense_and_reference(self):
        rng=np.random.default_rng(2389)
        for slope in (-.04,0,.02):
            g=np.r_[80,95,100,105,120,126,130,150,rng.uniform(60,280,40)].astype(float)
            off=rng.uniform(1,4,len(g))
            for eps in (0,.02,.05,.1):
                qg=.8;qs=np.array([.2,1.6,.45])
                exact=continuum(off,slope,g,qg,qs,eps)
                ref=intervals(off,slope,g,qg,qs,0)['glucose_mondrian']
                self.assertTrue(np.all(exact['partition_envelope'][0]<=ref[0]+1e-9))
                self.assertTrue(np.all(exact['partition_envelope'][1]>=ref[1]-1e-9))
                for d in np.linspace(-1,1,301):
                    z=exact_at(off,slope,g*(1+d*eps),qg,qs,eps)
                    for m in METHODS:
                        self.assertTrue(np.all(exact[m][0]>=z[m][0]-1e-9),m)
                        self.assertTrue(np.all(exact[m][1]<=z[m][1]+1e-9),m)
                if eps==0:
                    for m,(l,h) in exact.items():
                        a,b=intervals(off,slope,g,qg,qs,0)[m]
                        np.testing.assert_allclose(l,a);np.testing.assert_allclose(h,b)
if __name__=='__main__':unittest.main()
