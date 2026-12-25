"""Exact rational-arithmetic kickoff test of asymmetric report events.
Synthetic step intervals, not empirical model results. Reproducible standalone.
"""
from fractions import Fraction as F
import random, json
from pathlib import Path
from itertools import product

# Piecewise-constant intervals C(x): (lower,upper,right-closed outcome) by
# underlying cells (0,t1], (t1,t2], ..., (tk,infinity), fixed other covariates.
def hull(v,a,b,cuts,vals):
    low, high = v/(1+b), v/(1-a)
    edges=[F(0)]+cuts+[None]
    # Solve inverse feasibility in x-space (strict lower, inclusive upper).
    ids=[i for i,(l,u) in enumerate(zip(edges[:-1],edges[1:]))
         if high>l and (u is None or low<=u)]
    assert ids
    return min(vals[i][0] for i in ids),max(vals[i][1] for i in ids)

def events(g,a,b,cuts):
    lo,hi=g*(1-a),g*(1+b)
    points=sorted({lo,hi}|{t*m for t in cuts for m in (1-a,1+b) if lo<=t*m<=hi})
    return sorted(set(points+[ (x+y)/2 for x,y in zip(points,points[1:]) ]))

def cert(g,a,b,cuts,vals):
    vals2=[hull(v,a,b,cuts,vals) for v in events(g,a,b,cuts)]
    return max(x[0] for x in vals2),min(x[1] for x in vals2)

# Independent report-space oracle: form each cell's possible reports directly.
def report_hull(v,a,b,cuts,vals):
    e=[F(0)]+cuts+[None]
    ids=[i for i,(l,u) in enumerate(zip(e[:-1],e[1:]))
         if v>l*(1-a) and (u is None or v<=u*(1+b))]
    assert ids
    return min(vals[i][0] for i in ids),max(vals[i][1] for i in ids)

rng=random.Random(20261226)
tested=report_checks=boundary_checks=0
for _ in range(600):
    k=rng.randrange(1,9)
    cuts=sorted(F(t) for t in rng.sample(range(45,350),k))
    vals=[(F(i,10),F(i+w,10)) for i,w in [(rng.randrange(20,120),rng.randrange(1,50)) for _ in range(k+1)]]
    g=F(rng.randrange(45,350))
    a,b=F(rng.randrange(0,40),100),F(rng.randrange(0,61),100)
    c=cert(g,a,b,cuts,vals)
    base=vals[sum(g>t for t in cuts)]
    assert c[0]<=base[0]<=base[1]<=c[1]
    lo,hi=g*(1-a),g*(1+b)
    ev=events(g,a,b,cuts)
    # Include exact boundary reports and an independent dense grid.
    alt=sorted(set(ev+[lo+(hi-lo)*F(i,251) for i in range(252)]))
    hs=[]
    for v in alt:
        h=hull(v,a,b,cuts,vals)
        assert h==report_hull(v,a,b,cuts,vals)
        assert h[0]<=c[0]<=c[1]<=h[1]
        hs.append(h)
        report_checks+=1
    assert c==(max(x[0] for x in hs),min(x[1] for x in hs))
    # Force true value at a tree split, and stress asymmetric/zero endpoints.
    for t in cuts:
        for aa,bb in ((F(0),F(0)),(a,b),(b,a)):
            cc=cert(t,aa,bb,cuts,vals)
            base2=vals[sum(t>q for q in cuts)]
            assert cc[0]<=base2[0]<=base2[1]<=cc[1]
            for v in events(t,aa,bb,cuts):
                assert hull(v,aa,bb,cuts,vals)==report_hull(v,aa,bb,cuts,vals)
            boundary_checks+=1
    tested+=1
out={'status':'synthetic prototype verification only; no fitted R06 models',
     'seed':20261226,'step_interval_configurations':tested,'report_checks':report_checks,
     'boundary_configurations':boundary_checks,'failures':0,
     'arithmetic':'fractions.Fraction exact rational; separate inverse-input and forward-report feasibility',
     'limits':'fixed z; finite step functions with right-closed cells; does not validate floating-point library tree routing, full ensemble extraction, probability, or continuous GAM.'}
Path(__file__).with_name('R06_Certificate_Prototype_Results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
