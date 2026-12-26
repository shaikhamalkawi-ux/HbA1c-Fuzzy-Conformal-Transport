"""Exact gap formula for arbitrary finite closed intervals with common dilation.
Integer/rational arithmetic on half-unit grid; independent overlap graph and endpoint sweep."""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import random

def formula(intervals,p=F(0),q=F(0)):
    assert intervals and p>=0 and q>=0
    d=sorted(intervals)
    M=d[0][1];gaps=[]
    for l,u in d[1:]:
        gaps.append(l-M)
        M=max(M,u)
    return 1+sum(g>p+q for g in gaps),sum(max(F(0),g-p-q) for g in gaps),max([F(0),*gaps])

def oracle(intervals,p,q):
    d=[(l-p,u+q) for l,u in intervals]
    # Graph connectivity, independent of sort/merge formula.
    unseen=set(range(len(d)));k=0
    while unseen:
        k+=1; stack=[unseen.pop()]
        while stack:
            i=stack.pop();l,u=d[i]
            hit={j for j in unseen if max(l,d[j][0])<=min(u,d[j][1])}
            unseen-=hit;stack.extend(hit)
    endpoints=sorted(set(x for i in d for x in i))
    gap=sum(b-a for a,b in zip(endpoints,endpoints[1:]) if not any(l<=(a+b)/2<=u for l,u in d))
    return k,gap

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);a=ap.parse_args()
    rng=random.Random(20261226);cases=10000;assertions=0;disconnected=0
    examples=[[(F(0),F(10)),(F(3),F(4)),(F(11),F(12))],[(F(0),F(0)),(F(2),F(4)),(F(4),F(4))],[(F(-3),F(3))],[(F(0),F(1)),(F(0),F(2)),(F(3),F(3))]]
    def check(d,p,q):
        nonlocal assertions,disconnected
        k,g,t=formula(d,p,q);ok,og=oracle(d,p,q)
        assert k==ok;assertions+=1
        assert g==og;assertions+=1
        assert (k==1)==(p+q>=t);assertions+=1
        disconnected+=k>1
        return t
    for i in range(cases):
        d=[]
        for _ in range(rng.randint(1,18)):
            l=F(rng.randint(-60,60),2);u=l+F(rng.randint(0,32),2);d.append((l,u))
        rng.shuffle(d)
        pp=F(rng.randint(0,16),4);qq=F(rng.randint(0,16),4)
        t=check(d,pp,qq)
        # Exact equality must connect, and a positive shortfall must disconnect.
        check(d,t/3,2*t/3)
        if t>0:check(d,F(0),t-F(1,100))
    for d in examples:
        t=check(d,F(0),F(0));check(d,F(0),t)
    # Nested interval counterexample to adjacent endpoints alone.
    assert formula(examples[0])[2]==1;assertions+=1
    # Equal interval half-width result follows when original intervals are point masses.
    for i in range(1000):
        c=sorted(F(rng.randint(-50,50),3) for _ in range(rng.randint(1,16)))
        q=F(rng.randint(0,20),3);d=[(x,x) for x in c]
        k,g,t=formula(d,q,q);diff=[b-a for a,b in zip(c,c[1:])]
        assert k==1+sum(x>2*q for x in diff);assertions+=1
        assert g==sum(max(F(0),x-2*q) for x in diff);assertions+=1
        assert t==max([F(0),*diff]);assertions+=1
    result={'random_unequal_maps':cases,'deterministic_maps':len(examples),'equal_width_reductions':1000,'exact_assertions':assertions,'disconnected_test_configurations':disconnected,'oracle':'independent intersection graph and endpoint sweep, exact fractions','passed':True}
    Path(a.out).write_text(json.dumps(result,indent=2)+'\n');print(result)
if __name__=='__main__':main()
