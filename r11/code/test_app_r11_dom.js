// Node DOM-contract test: runs the actual application script, checks generated content and change callbacks without a browser layout engine.
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(process.argv[2]||'R11/app/r11.html','utf8');const nodes={};
class Element {
 constructor(id){this.id=id;this.value='';this.handlers={};this.style={setProperty(){}};this.classList={toggle(){}};this.dataset={tab:id};this.attrs={};this._html=''}
 set innerHTML(x){this._html=x;this.options=[...x.matchAll(/<option value="([^"]+)">/g)].map(m=>m[1]);if(this.options.length)this.value=this.options[0]}
 get innerHTML(){return this._html}
 addEventListener(k,fn){this.handlers[k]=fn}
 setAttribute(k,v){this.attrs[k]=v}
 querySelectorAll(){return []}
}
for(const m of html.matchAll(/\bid="([^"]+)"/g))nodes[m[1]]=new Element(m[1]);const tabs=[...html.matchAll(/data-tab="([^"]+)"/g)].map(m=>new Element(m[1]));
const document={getElementById:id=>nodes[id],querySelectorAll:q=>q==='[data-tab]'?tabs:[]};
const scripts=[...html.matchAll(/<script>([\s\S]*?)<\/script>/g)];assert.equal(scripts.length,1);vm.runInNewContext(scripts[0][1],{document,console});
let checks=0;const select=(id,v)=>{assert(nodes[id].options.includes(v));nodes[id].value=v;nodes[id].handlers.change?.()};const rows=id=>((nodes[id].innerHTML.match(/<tbody>([\s\S]*?)<\/tbody>/)||[])[1]||'').match(/<tr>/g)?.length||0;
function grid(ids,table,n,i=0){if(i===ids.length){assert.equal(rows(table),n,table);checks++;return}for(const x of nodes[ids[i]].options){select(ids[i],x);grid(ids,table,n,i+1)}}
grid(['compCohort','compModel','compLevel'],'compTable',10);
grid(['simNoise','simTrees','simDepth','simLevel'],'simTable',4);
grid(['assayCode','assayModel'],'assayTable',10);grid(['externalCohort'],'externalTable',3);
grid(['riskCohort','riskModel'],'riskTable',3);grid(['unionModel','unionScenario'],'unionTable',1);
grid(['bootCohort','bootModel','bootMetric'],'bootTable',8);
select('bootCohort','NHANES III');select('bootModel','affine_fasting');select('bootMetric','score');assert(nodes.bootTable.innerHTML.includes('-0.408'));assert(nodes.bootTable.innerHTML.includes('499'));checks+=2;
select('compCohort','NHANES III');select('compModel','affine_fasting');select('compLevel','0.9');assert(nodes.compTable.innerHTML.includes('97.71%'));assert(nodes.compTable.innerHTML.includes('99.29%'));checks+=2;
assert.equal(rows('nhTable'),8);checks++;assert(html.includes('<title>Exact Prediction Sets and Decision-Stability Radii — R11</title>'));checks++;
grid(['decCohort','decModel','decLevel'],'decTable',8);grid(['decCohort','decModel'],'radiusTable',7);
grid(['dhScope','dhModel','dhLevel'],'dhTable',5);grid(['epaReport','epaLevel'],'epaTable',3);
select('decCohort','NHANES III');select('decModel','affine_fasting');select('decLevel','0.9');assert(nodes.decTable.innerHTML.includes('97.71%'));checks++;
select('epaLevel','0.95');assert(nodes.epaTable.innerHTML.includes('0.00%'));checks++;
select('dirCohort','NHANES III');select('dirMethod','affine_fasting_certificate');assert.equal(rows('dirTable'),30);assert(nodes.dirTable.innerHTML.includes('22.38%'));assert.equal(rows('marginTable'),2);checks+=3;
select('dirMethod','logistic_matched_affine_fasting');assert.equal(rows('dirTable'),4);assert(nodes.dirTable.innerHTML.includes('16.47%'));checks+=2;
nodes.exampleA.value='20';nodes.exampleB.value='20';nodes.exampleA.handlers.input();assert(nodes.exampleResult.innerHTML.includes('lost'));nodes.exampleA.value='19';nodes.exampleA.handlers.input();assert(nodes.exampleResult.innerHTML.includes('preserved'));checks+=2;
console.log(JSON.stringify({passed:true,checks,scope:'Actual script execution with stub DOM; no browser layout or rendering verified'},null,2));
