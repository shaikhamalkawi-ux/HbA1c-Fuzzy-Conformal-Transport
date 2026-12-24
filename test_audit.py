import unittest
import numpy as np
from audit import bounds,envelope,intervals,quantile,bin_id
class AuditTests(unittest.TestCase):
    def test_quantile(self):
        self.assertEqual(quantile(np.arange(1,20)),18)
    def test_zero(self):
        o=np.array([.2,.3,.4]);g=np.array([100.,126.,80.]);qs=np.array([.3,.5,1.2])
        r=intervals(o,.01,g,.5,qs,0)
        for a,b in zip(r['glucose_mondrian'],r['partition_envelope']): np.testing.assert_allclose(a,b)
    def test_nested_and_containment(self):
        rng=np.random.default_rng(123);g=rng.uniform(50,350,5000);offset=rng.normal(4,.5,len(g));qs=np.array([.4,.7,1.3])
        for slope in (-.023,0,.015):
            q=qs[bin_id(g)]; truth=offset+slope*g
            for eps in (.02,.05,.1):
                for e in np.linspace(-eps,eps,21):
                    obs=g*(1+e);l,h=bounds(obs,eps)
                    a,b=envelope(offset,slope,l,h,qs)
                    self.assertTrue(np.all(a<=truth-q+1e-10));self.assertTrue(np.all(b>=truth+q-1e-10))
                    l2,h2=bounds(obs,eps,.5);a2,b2=envelope(offset,slope,l2,h2,qs)
                    self.assertTrue(np.all(a<=a2+1e-10));self.assertTrue(np.all(b>=b2-1e-10))
    def test_boundary(self):
        o=np.array([0.]);l=np.array([99.]);h=np.array([101.]);a,b=envelope(o,.01,l,h,np.array([.2,1.,.4]))
        self.assertAlmostEqual(a[0],0.);self.assertAlmostEqual(b[0],2.01)
if __name__=='__main__':unittest.main()
