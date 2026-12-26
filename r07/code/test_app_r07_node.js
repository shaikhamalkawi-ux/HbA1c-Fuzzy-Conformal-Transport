const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(process.argv[2],'utf8');const raw=html.match(/<script>([\s\S]*?)<\/script>/)[1];
let nodes={};class Node{constructor(id){this.id=id;this._html='';this.value='';this.textContent='';this.listeners={};this.dataset={};this.classList={toggle(){}}}set innerHTML(v){this._html=v;let opts=[...v.matchAll(/<option value="([^"]*)">/g)].map(x=>x[1]);if(opts.length){this.options=opts;this.value=opts[0]}}get innerHTML(){return this._html}addEventListener(n,fn){this.listeners[n]=fn}setAttribute(){}}
let tabs=['external','risk','union','nh','methods'].map(k=>{let n=new Node(k);n.dataset.tab=k;return n});let document={getElementById(id){return nodes[id]??(nodes[id]=new Node(id))},querySelectorAll(s){return s==='[data-tab]'?tabs:tabs.map(t=>document.getElementById(t.id))}};
let context=vm.createContext({document,console});vm.runInContext(raw,context);let tests=0;let node=k=>nodes[k];
function rows(k,n){assert.equal((node(k).innerHTML.match(/<tbody>[\s\S]*?<\/tbody>/)[0].match(/<tr>/g)||[]).length,n);assert(!node(k).innerHTML.includes('NaN'));tests++}
for(let x of node('externalCohort').options){node('externalCohort').value=x;node('externalCohort').listeners.change();rows('externalTable',3)}
for(let c of node('riskCohort').options){node('riskCohort').value=c;for(let m of node('riskModel').options){node('riskModel').value=m;node('riskModel').listeners.change();rows('riskTable',3);assert.equal((node('riskDecomp').innerHTML.match(/class="kv"/g)||[]).length,4)}}
for(let m of node('unionModel').options){node('unionModel').value=m;for(let s of node('unionScenario').options){node('unionScenario').value=s;node('unionScenario').listeners.change();rows('unionTable',1)}}
rows('nhTable',8);for(let t of tabs){t.listeners.click();tests++}
console.log(JSON.stringify({tests,allPass:true,scope:'JS runtime with minimal DOM stubs; no layout/browser rendering'},null,2));
