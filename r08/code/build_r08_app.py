"""Extend the prior aggregate dashboard with R08 in-browser controls; no person-level data."""
import argparse,json
from pathlib import Path
import pandas as pd
def main():
    p=argparse.ArgumentParser();p.add_argument('--results',required=True);p.add_argument('--app',required=True);a=p.parse_args();r=Path(a.results);ad=Path(a.app)
    D=json.loads((ad/'data_r07.json').read_text())
    comp=pd.read_csv(r/'r08_comparison_aggregate.csv');comp=comp[~comp.bootstrap].drop(columns=['bootstrap'])
    sim=pd.read_csv(r/'r08_simulation_aggregate.csv')
    assay=pd.read_csv(r/'r08_assay_aggregate.csv')
    for k,d in [('comparison',comp),('simulation',sim),('assay',assay)]:
        D[k]=json.loads(d.round(7).to_json(orient='records'))
    (ad/'data_r08.json').write_text(json.dumps(D,separators=(',',':'),allow_nan=False))
    s=(ad/'template_r07.html').read_text()
    s=s.replace('R07 research release','R08 research release').replace('<footer>R07','<footer>R08').replace('Prior + new full-panel wave records','Full-panel target-wave records').replace('New reduced-panel records','Additional reduced-panel records (R07)').replace('Measurement-anchored robust prediction under cross-population shift','Exact feasible prediction sets for disagreeing laboratory reports')
    s=s.replace('Explore actual paired-report evidence, exact set geometry and independent reduced-panel outcomes.','Compare ten procedures across observed paired reports, examine synthetic gap geometry, and review independent reduced-panel outcome evidence.')
    s=s.replace('<button data-tab="external" aria-selected="true">External cohorts</button>','<button data-tab="comparison" aria-selected="true">R08 comparisons</button><button data-tab="simulation" aria-selected="false">Synthetic geometry</button><button data-tab="assay" aria-selected="false">Assay sensitivity</button><button data-tab="external" aria-selected="false">External cohorts</button>').replace('id="external"><h2>','id="external"><h2>',1).replace('<section class="panel" id="external">','<section class="panel hide" id="external">')
    addition='''<section class="panel" id="comparison"><h2>R08 actual-pair comparisons</h2><p class="sub">40 fixed source splits. Coverage includes abstentions; width and interval score refer to finite predictions.</p>
<div class="filters"><label>Cohort <select id="compCohort"></select></label><label>Model <select id="compModel"></select></label><label>Nominal coverage <select id="compLevel"></select></label></div>
<div class="chart" id="compChart"></div><div class="scroll"><table id="compTable"></table></div><div class="note">Estimated weighting uses unlabeled target covariates, not outcomes. Its transport assumptions are not established. Symmetric and asymmetric selected hulls are source/anchor-development selected, not target-optimized.</div></section>
<section class="panel hide" id="simulation"><h2>Controlled synthetic gap experiment</h2><p class="sub">864,000 generated case evaluations, never counted as people or clinical data. Select the noise, model and nominal level.</p>
<div class="filters"><label>Noise SD <select id="simNoise"></select></label><label>Trees <select id="simTrees"></select></label><label>Maximum depth <select id="simDepth"></select></label><label>Nominal coverage <select id="simLevel"></select></label></div>
<div class="chart" id="simChart"></div><div class="scroll"><table id="simTable"></table></div><div class="note">Gaps can open and close as radius expands. In the earlier actual Chile evaluation there were zero disconnected sets. Synthetic length reductions are not clinical savings.</div></section>
<section class="panel hide" id="assay"><h2>Historical HbA1c method-code sensitivity</h2><div class="filters"><label>Method <select id="assayCode"></select></label><label>Model <select id="assayModel"></select></label></div><div class="chart" id="assayChart"></div><div class="scroll"><table id="assayTable"></table></div><div class="note">Historical instrument strata are not randomized; affinity method used for certain anomalous specimens. No numerical assay harmonization or causal effect is inferred. Nominal 90%.</div></section>'''
    s=s.replace('<section class="panel hide" id="external">',addition+'<section class="panel hide" id="external">')
    s=s.replace('href="r06.html"', 'href="r07.html">R07 archive</a><a href="r06.html"')
    js='''const CL={naive_bins:"Naive bins",naive_global:"Naive global",report_resampled:"Report resampling",local_normalized:"Local normalized",weighted_unlabeled:"Weighted unlabeled",uniform_width:"Uniform width",sym_fixed:"Symmetric fixed",asym_fixed:"Asymmetric fixed",sym_selected:"Symmetric selected",asym_selected:"Asymmetric selected"};
const order8=Object.keys(CL), unique=(d,k)=>[...new Set(d.map(v=>v[k]))], num=id=>Number(qs(id).value);
const levelText=x=>Math.round(x*100)+"%";
options("compCohort",unique(D.comparison,"cohort"));options("compModel",unique(D.comparison,"model"),x=>M[x]);options("compLevel",[.8,.9,.95],levelText);qs("compLevel").value=".9";qs("compLevel").value="0.9";
options("simNoise",[.15,.6]);options("simTrees",[1,8,24]);options("simDepth",[1,3,6]);options("simLevel",[.8,.9,.95],levelText);qs("simLevel").value="0.9";qs("simDepth").value="3";
const AC={1:"Diamat 1 (n=447)",2:"Diamat 2 (n=156)",3:"Diamat 3 (n=88)",4:"Affinity (n=42)"};options("assayCode",[1,2,3,4],x=>AC[x]);options("assayModel",unique(D.assay,"model"),x=>M[x]);
function ordered(rows){return order8.map(k=>rows.find(x=>x.method===k)).filter(Boolean)}
function renderComp(){let r=ordered(D.comparison.filter(x=>x.cohort===qs("compCohort").value&&x.model===qs("compModel").value&&x.level===num("compLevel")));chart("compChart",r.map(x=>[CL[x.method],x.coverage_all]));table("compTable",["Procedure","N","Issued","Coverage (all)","Width (pp)","Score"],r.map(x=>[CL[x.method],x.n,pct(x.issued),pct(x.coverage_all),fmt(x.width),fmt(x.score)]));qs("compChart").querySelectorAll(".track").forEach(el=>el.style.setProperty("--nominal",Math.round(num("compLevel")*100)+"%"))}
function renderSim(){let r=D.simulation.filter(x=>x.noise_sd===num("simNoise")&&x.trees===num("simTrees")&&x.depth===num("simDepth")&&x.level===num("simLevel")).sort((a,b)=>a.radius-b.radius);chart("simChart",r.map(x=>[pct(x.radius)+" radius",x.disconnected]));table("simTable",["Radius","Disconnected","Hull coverage","Union coverage","Hull width","Union length","Gap length"],r.map(x=>[pct(x.radius),pct(x.disconnected),pct(x.coverage_hull),pct(x.coverage_union),fmt(x.hull_width),fmt(x.union_length),fmt(x.gap_length)]))}
function renderAssay(){let r=ordered(D.assay.filter(x=>x.method_code===num("assayCode")&&x.model===qs("assayModel").value));chart("assayChart",r.map(x=>[CL[x.method],x.coverage_all]));table("assayTable",["Procedure","N","Issued","Coverage (all)","Width (pp)","Score"],r.map(x=>[CL[x.method],x.n,pct(x.issued),pct(x.coverage_all),fmt(x.width),fmt(x.score)]))}
["compCohort","compModel","compLevel"].forEach(k=>qs(k).addEventListener("change",renderComp));["simNoise","simTrees","simDepth","simLevel"].forEach(k=>qs(k).addEventListener("change",renderSim));["assayCode","assayModel"].forEach(k=>qs(k).addEventListener("change",renderAssay));renderComp();renderSim();renderAssay();
'''
    # Use explicit dynamic nominal line for comparison and remove the coverage target line from disconnected-rate chart.
    s=s.replace('.track:after{','.track:after{').replace('left:90%','left:var(--nominal,90%)')
    s=s.replace('</style>','#simChart .target{display:none} select{min-height:42px;line-height:1.3;font-size:14px;padding:8px 10px;} #compChart .barline,#assayChart .barline{grid-template-columns:minmax(110px,170px) 1fr 55px} @media(max-width:600px){#compChart .barline,#assayChart .barline{grid-template-columns:116px 1fr 52px;font-size:.82rem}} </style>')
    s=s.replace('<h3>Evaluation boundaries</h3>','<h3>R08 gap and comparison evidence</h3><p>With equal-width intervals, disconnectedness occurs exactly when a sorted adjacent center gap exceeds twice the half-width. Feasible sets can grow while internal gap length decreases. See the synthetic geometry and real-pair comparisons; the latter include finite issuance and score trade-offs.</p><h3>Evaluation boundaries</h3>')
    s=s.replace('external();risk();union();nh();','external();risk();union();nh();\n'+js)
    # Keep template and fully standalone combined result.
    (ad/'template_r08.html').write_text(s)
    (ad/'r08.html').write_text(s.replace('__DATA__',(ad/'data_r08.json').read_text()))
if __name__=='__main__':main()
