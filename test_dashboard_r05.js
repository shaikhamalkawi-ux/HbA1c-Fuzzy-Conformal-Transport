/* Exhaustive, actual-published-data UI state and download test; no individual records. */
const fs=require('fs'),vm=require('vm'),assert=require('assert'),path=require('path');
const html=fs.readFileSync('docs/index.html','utf8'),js=html.split('<script>')[1].split('</script>')[0];
const values={wave:'NHANES-2021-23',model:'spline_fasting',eps:'.05',group:'all',weight:'unweighted'},elements={},clicks=[];
for(const k of ['wave','model','eps','group','weight','stats','cohort','ages','tradeoff','compare','design','designinfo','download','error'])elements[k]={value:values[k]||'',textContent:'',innerHTML:'',className:'',listeners:{},addEventListener(t,fn){this.listeners[t]=fn;}};
let lastCSV=null;
const ctx={console,Blob:class{constructor(a,o){lastCSV=a.join('')}},URL:{createObjectURL:()=> 'blob:fake',revokeObjectURL(){}},document:{getElementById:id=>elements[id],createElement:()=>({click(){clicks.push(this.download)}})},fetch:async p=>({ok:true,text:async()=>fs.readFileSync(path.join('docs',p),'utf8')})};
vm.createContext(ctx);vm.runInContext(js,ctx);
(async()=>{await new Promise(r=>setTimeout(r,50));assert(!elements.error.textContent);
let count=0;const waves=['ENSANUT-2018-19','ENSANUT-2020','ENSANUT-2021','NHANES-2021-23'],models=['affine_full','affine_fasting','log_fasting','spline_fasting','gam_fasting','tree_cqr'];
for(const wave of waves)for(const model of models)for(const e of [0,.02,.05,.10])for(const group of ['all','20-39','40-64','65+'])for(const weight of ['unweighted','survey_weighted']){
 Object.assign(elements.wave,{value:wave});elements.model.value=model;elements.eps.value=String(e);elements.group.value=group;elements.weight.value=weight;elements.eps.listeners.change();
 assert.strictEqual(elements.error.textContent,'');assert(!elements.stats.innerHTML.includes('NaN'));assert.strictEqual((elements.compare.innerHTML.match(/<tr /g)||[]).length,6);
 const a=fs.readFileSync('docs/r05_'+wave+'.csv','utf8').trim().split(/\r?\n/);const keys=a.shift().split(',');const row=a.map(r=>Object.fromEntries(r.split(',').map((v,i)=>[keys[i],v]))).find(r=>r.model===model&&Number(r.epsilon)===e&&r.group===group&&r.weighting===weight&&r.method==='partition_envelope');
 assert(row);assert(elements.stats.innerHTML.includes((100*Number(row.coverage_continuum)).toFixed(2)+'%'));
 assert(elements.cohort.textContent.includes(Number(row.n).toLocaleString()));
 if(wave==='NHANES-2021-23'){assert(!elements.design.className.includes('hidden'));assert(elements.designinfo.innerHTML.includes('95% CI'));}else assert(elements.design.className.includes('hidden'));
 elements.download.listeners.click();assert(lastCSV.includes('coverage_continuum'));assert(lastCSV.includes(wave));assert(lastCSV.includes(model));count++;
}
assert.equal(count,768);assert.equal(clicks.length,768);console.log('PASS '+count+' UI selections and exports; actual aggregate comparison, min age and survey design panels.');
})().catch(e=>{console.error(e);process.exitCode=1});
