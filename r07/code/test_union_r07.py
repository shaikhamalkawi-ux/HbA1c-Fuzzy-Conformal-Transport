"""Deterministic synthetic checks complement the real-cohort geometry audit.
Not empirical or epidemiological evidence.
"""
import json
from pathlib import Path
import numpy as np
from union_r07 import merge,partition,active

def oracle_length(intervals):
    edges=sorted({float(x) for i in intervals for x in i})
    return sum(r-l for l,r in zip(edges[:-1],edges[1:]) if any(a<=(l+r)/2<=b for a,b in intervals))

def main():
    assert np.array_equal(merge([(1,2),(4,5)]),[[1,2],[4,5]])
    assert np.array_equal(merge([(1,2),(2,3)]),[[1,3]])
    assert np.array_equal(merge([(1,1),(2,2),(3,3)]),[[1,1],[2,2],[3,3]])
    assert np.array_equal(merge([(1,5),(2,4),(0,1)]),[[0,5]])
    part=partition([100,126])
    at100=active(part,np.array([100.]),np.array([100.]))[0]
    assert np.array_equal(part[at100],np.array([[100.,100.,1.,100.]]))
    at126=active(part,np.array([126.]),np.array([126.]))[0]
    assert np.array_equal(part[at126],np.array([[126.,126.,1.,126.]]))
    assert active(part,np.array([99.]),np.array([127.]))[0].sum()==5
    assert active(part,np.array([101.]),np.array([125.]))[0].sum()==1
    # Coincident split/calibration boundary may differ from both open cells.
    intervals=[(0,1),(3,4),(6,7),(8,9),(10,11)]
    hit=merge(np.asarray(intervals)[active(part,np.array([99.]),np.array([101.]))[0]])
    assert np.array_equal(hit,[[0,1],[3,4],[6,7]])
    assert hit[-1,1]-hit[0,0]-sum(hit[:,1]-hit[:,0])==4
    assert not ((hit[:,0]<=2)&(hit[:,1]>=2)).any() # true gap hit in hull, not union
    rng=np.random.default_rng(20261226)
    for k in range(1000):
        i=np.sort(rng.integers(-50,51,size=(rng.integers(1,30),2)),axis=1)
        S=merge(i)
        assert np.all(S[:-1,1]<S[1:,0])
        assert S[:,1].__sub__(S[:,0]).sum()==oracle_length(i)
        assert S[-1,1]-S[0,0]-sum(S[:,1]-S[:,0])==sum(S[1:,0]-S[:-1,1])
        for xx in rng.integers(-55,56,30):
            assert ((i[:,0]<=xx)&(i[:,1]>=xx)).any()==((S[:,0]<=xx)&(S[:,1]>=xx)).any()
    result={'deterministic_checks':11,'random_union_cases':1000,
            'random_membership_checks':30000,'result':'pass',
            'scope':'synthetic algorithmic verification only, not patient or external-validation evidence'}
    outfile=Path(__file__).with_name('synthetic_union_QA.json')
    outfile.write_text(json.dumps(result,indent=2)+'\n')
    print(result)
if __name__=='__main__':main()
