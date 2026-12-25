from experiment_r06 import *
from fractions import Fraction as F
import sys
def main(root,out):
 src=source_cohort(root/'R06_work/J');cc=chile(root);cc=cc[cc.alternative.gt(0)].sample(24,random_state=20261226);x=cc[FEATURES].to_numpy(float);v=cc.alternative.to_numpy();count=0;direct=0
 # Independent oracle enumerates actual threshold endpoints plus interiors of clipped cells.
 for k in ('qrf5','boost5'):
  m=Ensemble(src,20261001,k)
  for a,b in ((0.,0.),(.05,.05),(.115151515,.091101695),(.1,.25)):
   l,h=m.hull(x,v,a,b)
   for i in range(len(x)):
    L=v[i]/(1+b);U=v[i]/(1-a);points=np.unique(np.r_[L,U,m.cuts[(m.cuts>L)&(m.cuts<U)]]);pts=np.unique(np.r_[points,(points[1:]+points[:-1])/2])
    xx=np.repeat(x[i:i+1],len(pts),axis=0);xx[:,2]=pts;ll,hh,_=m.clean(xx)
    assert abs(l[i]-min(ll))<1e-9 and abs(h[i]-max(hh))<1e-9,(k,i,a,b)
    count+=2
  # Explicit routing vs library on observed rows (no threshold-side claim for library's float32).
  if k=='qrf5':
   for tr in m.ts: assert np.array_equal(route(tr,x),tr.apply(x));direct+=len(x)
  else:
   y=np.sort(np.column_stack([z.predict(x) for z in m.boost]),axis=1)
   np.testing.assert_allclose(m.raw(x),y,atol=1e-10,rtol=0);direct+=y.size
 # Check asymmetric actual-report hull against dense finite oracle for all six legacy families.
 for model in MODELS+['gam_fasting','tree_cqr']:
  pa=make_model(src,20261001,model)
  for a,b in ((0.,0.),(.115151515,.091101695),(.1,.25)):
   l,h=existing_hull(cc,model,pa,v,a,b);g=v[:,None]*np.linspace(1/(1+b),1/(1-a),601)[None,:]
   for i in range(len(cc)):
    d=cc.iloc[[i]].loc[cc.index.repeat(0)] if False else pd.concat([cc.iloc[[i]]]*601,ignore_index=True);d.LBXGLU=g[i]
    ll,hh=existing_hull(d,model,pa,g[i],0.,0.)
    assert l[i]<=min(ll)+1e-8 and h[i]>=max(hh)-1e-8
    count+=2
 (out/'fitted_geometry_QA.json').write_text(json.dumps({'independent_interval_endpoint_checks':count,'library_observed_row_routing_checks':direct,'failures':0,'scope':'exact step hull compared to independent clipped-cell midpoint/endpoint enumeration; continuous legacy hull compared to dense grid containment (not exact proof); first seed and 24 actual Chile rows; no participant outputs'},indent=2))
 print('PASS',count,direct)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
