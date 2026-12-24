"""Independent monotonicity, dense report coverage, and affine-oracle regression."""
import unittest
import numpy as np
from nonlinear_audit import Geometry, gbasis
from external_audit import continuum
from audit import METHODS, BINS
class NonlinearTest(unittest.TestCase):
    def test_affine_event_regression(self):
        rng=np.random.default_rng(454)
        for slope in (-.07,0,.07):
            g=np.r_[np.array([95.,100.,105.,120.,126.,132.]),rng.uniform(45,400,30)];off=rng.normal(5,1,len(g));q=np.array([.4,1.5,.9]);qg=.8
            for e in (0,.02,.05,.10):
                a=Geometry(g,e).interval('affine_full',off,np.array([100*slope]),qg,q)
                b=continuum(off,slope,g,qg,q,e)
                for m in METHODS:
                    np.testing.assert_allclose(a[m][0],b[m][0],atol=1e-10)
                    np.testing.assert_allclose(a[m][1],b[m][1],atol=1e-10)
    def test_nonlinear_dense_report_oracle(self):
        rng=np.random.default_rng(455)
        # Independent scalar formula per support-bin endpoint.
        for model,coef in [('log_fasting',np.array([2.])),('log_fasting',np.array([-2.])),('spline_fasting',np.array([.5,2.,.1,3.])),('spline_fasting',np.zeros(4))]:
            for g in (79.,95.,100.,105.,120.,126.,132.,180.,869.):
                q=np.array([.4,1.3,.7]);e=.10;offset=5.
                def f(v):
                    if model=='log_fasting':return offset+coef[0]*np.log(v/100.)
                    return offset+(coef[0]*min(v,100)+coef[1]*min(max(v-100,0),26)+coef[2]*min(max(v-126,0),54)+coef[3]*max(v-180,0))/100
                lo,hi=Geometry(np.array([g]),e).interval(model,np.array([offset]),coef,.8,q)['partition_envelope']
                ref=f(g);r=q[np.searchsorted([100,126],g,side='right')]
                self.assertLessEqual(lo[0],ref-r+1e-10);self.assertGreaterEqual(hi[0],ref+r-1e-10)
                # Independent interval hull dense report oracle; cert must be subset.
                lows=[];highs=[]
                for v in np.linspace(g*(1-e),g*(1+e),2001):
                    a=v/(1+e);b=v/(1-e);ls=[];hs=[]
                    for j in range(3):
                        x=max(a,BINS[j]);y=min(b,BINS[j+1])
                        if x<=y and x<BINS[j+1]:
                            ls.append(min(f(x),f(y))-q[j]);hs.append(max(f(x),f(y))+q[j])
                    lows.append(min(ls));highs.append(max(hs))
                self.assertGreaterEqual(lo[0]+1e-9,max(lows));self.assertLessEqual(hi[0]-1e-9,min(highs))
                # Dense grid approaches all one-sided extreme limits to resolution fairness.
                self.assertLess(abs(lo[0]-max(lows)),.005);self.assertLess(abs(hi[0]-min(highs)),.005)
    def test_separable_monotone_identity(self):
        for fn in (lambda z:np.log(z),lambda z:-np.log(z),lambda z:np.maximum(z-6,0),lambda z:-np.maximum(z-6,0)):
            for z in (3.,6.,11.):
                reports=np.linspace(.95*z,1.05*z,151);a=fn(reports/1.05);b=fn(reports/.95)
                self.assertAlmostEqual(np.minimum(a,b).max(),fn(z),places=12)
                self.assertAlmostEqual(np.maximum(a,b).min(),fn(z),places=12)
    def test_nonmonotone_counterexample(self):
        # f(z)=(z-1)^2, z=1, e=0.1. Every inverse support has
        # minimum 0 but maximum bounded strictly away from 0.
        z=1.;e=.1;v=np.linspace(z*(1-e),z*(1+e),10001)
        a=(v/(1+e)-z)**2;b=(v/(1-e)-z)**2
        self.assertGreater(np.maximum(a,b).min(),.005)
        self.assertAlmostEqual(np.maximum(a,b).min(),.01,places=5)
if __name__=='__main__':unittest.main()
