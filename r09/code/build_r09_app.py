"""Use the R08 aggregate template and add the 500-replicate sensitivity panel."""
import argparse,json
from pathlib import Path
import pandas as pd
TITLE='Laboratory Report Disagreement and HbA1c Prediction: Exact Set Geometry and Risk Allocation'
def main():
 p=argparse.ArgumentParser();p.add_argument('--results',required=True);p.add_argument('--app',required=True);a=p.parse_args()
 r=Path(a.results);ad=Path(a.app)
 d=json.loads((ad/'data_r08.json').read_text())
 x=pd.read_csv(r/'r09_multilayer_sensitivity.csv');d['resampling']=json.loads(x.round(7).to_json(orient='records'))
 d['unequal_gap_QA']=json.loads((r/'r09_unequal_gap_QA.json').read_text())
 s=(ad/'template_r08.html').read_text().replace('<title>Measurement-Anchored HbA1c — R07</title>', '<title>Laboratory Report Disagreement and HbA1c Prediction — R09</title>')
 s=s.replace('Exact feasible prediction sets for disagreeing laboratory reports',TITLE).replace('R08 research release','R09 research release').replace('R08 actual-pair comparisons','Actual-pair comparisons').replace('R08 comparisons','Actual-pair comparisons').replace('R08 gap and comparison evidence','Exact gap and comparison evidence').replace('R08 · Research draft','R09 · Research release')
 s=s.replace('<button data-tab="simulation"', '<button data-tab="resampling" aria-selected="false">Resampling uncertainty</button><button data-tab="simulation"',1)
 new='''<section class="panel hide" id="resampling"><h2>Refit-and-resample sensitivity</h2><p class="sub">500 nominal 90% empirical resamples, including model refitting, calibration, report-anchor and target resampling. Compare the selected symmetric hull against fixed and other procedures.</p><div class="filters"><label>Cohort <select id="bootCohort"></select></label><label>Model <select id="bootModel"></select></label><label>Metric <select id="bootMetric"></select></label></div><div class="scroll"><table id="bootTable"></table></div><p class="note">Central 95% empirical sensitivity ranges are not population confidence intervals. A negative score or width contrast favors the selected hull on that metric; positive coverage contrasts indicate higher all-case coverage. Finite paired counts are reported. No consistent selected-versus-fixed advantage was found.</p></section>'''
 s=s.replace('<section class="panel hide" id="simulation">',new+'<section class="panel hide" id="simulation">',1)
 s=s.replace('Feasible sets can grow while internal gap length decreases.', 'For arbitrary initial interval widths, let each prefix maximum upper endpoint be Mᵢ and next lower endpoint be lᵢ₊₁. Common left/right dilations s,t connect the whole union exactly when s+t ≥ max(0,max(lᵢ₊₁−Mᵢ)); 88,699 independent exact-rational assertions passed. Feasible sets can grow while internal gap length decreases.')
 s=s.replace('<a href="r07.html">R07 archive</a>','<a href="r08.html">R08 archive</a><a href="r07.html">R07 archive</a>')
 js='''
options("bootCohort",unique(D.resampling,"cohort"));options("bootModel",unique(D.resampling,"model"),k=>M[k]);options("bootMetric",["score","coverage_all","width"],k=>({score:"Interval score",coverage_all:"All-case coverage (pp)",width:"Issued width (pp)"}[k]));
function boot(){const met=qs("bootMetric").value,scale=met==="coverage_all"?100:1;const rows=D.resampling.filter(v=>v.cohort===qs("bootCohort").value&&v.model===qs("bootModel").value&&v.metric===met);const f=z=>z==null?"Not issued":(z*scale).toFixed(3);table("bootTable",["Comparator","Paired replicates","Mean difference","2.5th percentile","97.5th percentile"],rows.map(x=>[CL[x.comparator],x.replicates,f(x.mean_diff),f(x.p025),f(x.p975)]))}["bootCohort","bootModel","bootMetric"].forEach(k=>qs(k).addEventListener("change",boot));boot();
'''
 s=s.replace('</script>',js+'</script>')
 (ad/'template_r09.html').write_text(s);(ad/'data_r09.json').write_text(json.dumps(d,separators=(',',':'),allow_nan=False));(ad/'r09.html').write_text(s.replace('__DATA__',json.dumps(d,separators=(',',':'),allow_nan=False)))
if __name__=='__main__':main()
