"""Independent checks for equal-width sharp gap identity and critical radius bridge."""
import numpy as np,json,argparse
from pathlib import Path
from union_r07 import merge,partition,active
from simulation_r08 import activation
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args()
    rng=np.random.default_rng(90826);count=0
    for _ in range(10000):
        c=np.sort(rng.normal(5,2,rng.integers(1,50)));d=np.diff(c)
        q=float(rng.uniform(0,2));s=merge(zip(c-q,c+q));h=s[-1,1]-s[0,0]
        g=h-np.sum(s[:,1]-s[:,0]);formula=np.sum(np.maximum(d-2*q,0))
        np.testing.assert_allclose(g,formula,atol=1e-10)
        assert len(s)==1+np.count_nonzero(d>2*q)
        threshold=float(d.max()/2) if len(d) else 0
        assert (len(s)==1)==(q>=threshold)
        count+=3
    # v=100; right cell starts 110, then bridge at 120.
    # evaluate away from boundaries to avoid numerical equality ambiguity.
    P=partition([90.,110.,120.]);centers=np.array([4.5,4.5,4.5,7.5,7.5,6.,6.])
    # bridge wider than .5, exactly [5,7]
    radii=np.array([.05,.12,.20]); widths=np.array([.5,.5,.5,.5,.5,1.,1.])
    expected=[0.,2.,0.];gaps=[]
    for rad,gap in zip(radii,expected):
        act=active(P,np.array([100/(1+rad)]),np.array([100/(1-rad)]))[0]
        s=merge(zip(centers[act]-widths[act],centers[act]+widths[act]))
        g=s[-1,1]-s[0,0]-np.sum(s[:,1]-s[:,0]);np.testing.assert_allclose(g,gap,atol=1e-12);gaps.append(float(g));count+=1
    # endpoint closure: singleton included, next open interval excluded exactly at boundary.
    P=partition([100.]);p=active(P,np.array([100.]),np.array([100.]))[0]
    assert list(p)==[False,True,False];count+=1
    qa={'equal_radius_trials':10000,'assertions':count,'bridge_radii':radii.tolist(),'bridge_gap_lengths':gaps,'all_pass':True}
    Path(a.out).write_text(json.dumps(qa,indent=2));print(qa)
if __name__=='__main__':main()
