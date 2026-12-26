"""Independent exact-rational interval endpoint oracle for event formula."""
from fractions import Fraction as F
import numpy as np, json,sys,itertools
from pathlib import Path
from directional_r11 import critical,safe
# rational oracle evaluates the support directly; no critical-root calculation.
def mask(cells,v,a,b):
    A=v/(1+b);B=v/(1-a);ans=0
    for l,u,lc,uc,ok,m,c,n,d in cells:
        x=max(A,l);z=min(B,u)
        if x>z or (x==z and not(((x>l) or lc) and ((x<u) or uc) and x>0)):continue
        L=min(m*x+c,m*z+c);U=max(n*x+d,n*z+d)
        ans|=(1 if L<5 else 0)|(2 if U>=5 and L<7 else 0)|(4 if U>=7 else 0)
    return ans
rng=np.random.default_rng(1107);checks=0;boundary=0;eligible=0
for k in range(3001):
    # V in [10,20], finite support at checked radii contained in [1,40].
    edges=[1,10,15,20,40];v=F(int(rng.integers(10,21)))
    cs=[]
    for i,(l,u) in enumerate(zip(edges[:-1],edges[1:])):
        m=F(int(rng.integers(-3,4)),8);n=F(int(rng.integers(-3,4)),8);c=F(int(rng.integers(0,45)),8)
        d=c+max((m-n)*l,(m-n)*u)+F(int(rng.integers(0,12)),8)
        # alternating open and closed boundaries partition the domain
        cs.append((F(l),F(u),True,i==3,True,m,c,n,d))
    # constructed open upper endpoint threshold (included only as a limit)
    if k==0:
        v=F(12);cs=[(F(1),F(10),True,False,True,F(0),F(7,2),F(0),F(47,10)),(F(10),F(15),True,False,True,F(0),F(26,5),F(3,10),F(5,2)),(F(15),F(40),True,True,True,F(0),F(26,5),F(0),F(6))]
    cf=[tuple(float(x) if isinstance(x,F) else x for x in c) for c in cs]
    cert=critical(cf,np.array([float(v)]),(5,7));b0=mask(cs,v,F(0),F(0))
    assert cert[0][0]==b0
    eligible+=b0 in (1,2,4)
    # test exact rational radii from all cell edges and threshold crossings, plus random grids.
    As={F(0),F(1,10),F(1,4),F(1,2)};Bs=set(As)
    for l,u,lc,uc,ok,m,c,n,d in cs:
        pts=[l,u]+[(F(t)-C)/M for t in [5,7] for M,C in [(m,c),(n,d)] if M]
        for x in pts:
            if x>=v and x<=40:As.add(1-v/x)
            if 1<=x<=v:Bs.add(v/x-1)
    for a,b in itertools.chain(((a,F(0)) for a in As),((F(0),b) for b in Bs),((F(1,4),F(1,4)),(F(1,10),F(1,2)))):
        if a>=1 or v/(1-a)>40 or v/(1+b)<1:continue
        c0,ar,at,br,bt=cert
        # Compare exact-event equality using rational event converted to finite float.
        # Numerical tolerance only identifies equality, not the event flag.
        expected=(b0 in (1,2,4)) and (float(a)<ar[0]-1e-12 or (abs(float(a)-ar[0])<=1e-12 and not at[0])) and (float(b)<br[0]-1e-12 or (abs(float(b)-br[0])<=1e-12 and not bt[0]))
        truth=mask(cs,v,a,b) in (1,2,4)
        assert expected==truth,(k,cs,v,a,b,cert,truth)
        boundary+=int(b0 in (1,2,4) and (abs(float(a)-ar[0])<=1e-12 or abs(float(b)-br[0])<=1e-12));checks+=1
print(dict(maps=3001,initial_singleton=eligible,oracle_checks=checks,boundary_checks=boundary))
Path(sys.argv[1]).write_text(json.dumps(dict(maps=3001,initial_singleton=eligible,oracle_checks=checks,boundary_checks=boundary,failures=0),indent=2))
