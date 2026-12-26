"""Independent exhaustive tiny empirical DP and exact rational activation examples."""
import itertools,json,sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from decision_r10 import *
rng=np.random.default_rng(20261227)
checks={'ordinal_hull_singleton':0,'risk_implication':0,'activation':0,'dp_optimum':0}
for _ in range(5000):
    a=rng.integers(-20,21,(rng.integers(1,8),2));a=np.sort(a,axis=1)/2
    m=np.bitwise_or.reduce(mask_interval(a[:,0],a[:,1],(0,2)))
    h=mask_interval(a[:,0].min(),a[:,1].max(),(0,2))
    assert not m&~h and bool(singleton(m))==bool(singleton(h));checks['ordinal_hull_singleton']+=1
    for y in [-1.,0.,1.,2.,3.]:
      if singleton(m) and not (m&label(y,(0,2))):assert not np.any((a[:,0]<=y)&(y<=a[:,1]))
      checks['risk_implication']+=1
for v,l,u in itertools.product(range(1,11),range(1,11),range(1,11)):
 if l>=u:continue
 for lc,uc in itertools.product((False,True),repeat=2):
    rr,att=activation(np.array([float(v)]),l,u,lc,uc)
    rad=max(F(0),F(v,u)-1,1-F(v,l));assert abs(rr[0]-float(rad))<1e-14
    if rad<1:
      L=F(v)/(1+rad);U=F(v)/(1-rad);exact=(U>l or U==l and lc) and (L<u or L==u and uc)
      assert att[0]==exact
    checks['activation']+=1
for _ in range(450):
 z=np.sort(rng.integers(-8,9,rng.integers(2,9))).astype(float)
 n=len(z);m=int(rng.integers(1,n+1));sol=shortest_two(z,m);val=np.diff(sol,axis=1).sum()
 best=np.inf
 for sub in itertools.combinations(range(n),m):
    f=z[list(sub)];best=min(best,f[-1]-f[0])
    for cut in range(1,m):best=min(best,f[cut-1]-f[0]+f[-1]-f[cut])
 assert val==best and np.sum(np.any((z[:,None]>=sol[:,0])&(z[:,None]<=sol[:,1]),axis=1))>=m
 checks['dp_optimum']+=1
out=Path(sys.argv[1]);(out/'r10_math_QA.json').write_text(json.dumps(checks|{'total':sum(checks.values())},indent=2));print(checks)
