/* Local aggregate-only dashboard regression test (no network/browser required). */
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const p=__dirname+'/docs/';
const html=fs.readFileSync(p+'index.html','utf8');
const js=html.match(/<script>([\s\S]*?)<\/script>/)[1];
const e={};
for (const id of ['model','cycle','eps','weighting','cohortnote','cont-head','error','stats','coverage','ages','rows','fuzzy-panel','cut-rows','download']){
 e[id]={value:'',options:[{},{}],style:{},textContent:'',innerHTML:'',addEventListener(){}};
}
Object.assign(e.model,{value:'common'});Object.assign(e.cycle,{value:'ENSANUT-2020'});e.eps.value='.05';e.weighting.value='unweighted';
const sandbox={console,document:{getElementById:x=>e[x]},fetch:async path=>({ok:true,text:async()=>fs.readFileSync(p+path,'utf8')}),URL,Blob};vm.createContext(sandbox);vm.runInContext(js,sandbox);
setImmediate(()=>{
 assert(e.stats.innerHTML.includes('85.6%'),e.stats.innerHTML);
 assert(e.rows.innerHTML.includes('85.5%'),e.rows.innerHTML);
 let tested=0;
 for(const model of ['common','full']) for (const cyc of model==='common'?['ENSANUT-2020','2021-23','2015-16','2013-14']:['2021-23','2015-16','2013-14']) for(const eps of ['0','.02','.05','.1'])for(const w of model==='common'?['unweighted']:['unweighted','fasting_weighted']){
  e.model.value=model;e.cycle.value=cyc;e.eps.value=eps;e.weighting.value=w;
  vm.runInContext('draw()',sandbox);
  assert.equal(e.error.textContent,'');assert(e.rows.innerHTML.includes('Partition-aware hull'));assert(!e.rows.innerHTML.includes('undefined'));assert.equal(e['cont-head'].style.display,model==='common'?'':'none');tested++;
 }
 console.log('PASS dashboard',tested,'valid selection combinations and default numeric readback');
});
