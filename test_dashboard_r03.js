const fs=require('fs'),vm=require('vm'),assert=require('assert');
const p=__dirname+'/docs/',html=fs.readFileSync(p+'index.html','utf8'),js=html.match(/<script>([\s\S]*?)<\/script>/)[1];
const dom={},events={};for(const id of ['model','eps','weight','stats','chart','ages','rows','joint','download','error','cohort'])dom[id]={value:'',innerHTML:'',textContent:'',addEventListener(event,f){events[id+':'+event]=f}};
dom.model.value='full';dom.eps.value='.05';dom.weight.value='unweighted';let downloads=0;
const sandbox={console,document:{getElementById:id=>dom[id],createElement:()=>({click(){downloads++}})},fetch:async path=>({ok:true,text:async()=>fs.readFileSync(p+path,'utf8')}),Blob,URL};
vm.createContext(sandbox);vm.runInContext(js,sandbox);
setImmediate(()=>{assert(dom.stats.innerHTML.includes('85.24%'));assert(dom.stats.innerHTML.includes('79.81%'));assert(dom.joint.innerHTML.includes('76.12%'));let count=0;for(const m of ['full','common','extended'])for(const e of ['0','.02','.05','.10'])for(const w of ['unweighted','blood_weighted']){
dom.model.value=m;dom.eps.value=e;dom.weight.value=w;vm.runInContext('draw()',sandbox);assert.equal(dom.error.textContent,'');assert(dom.stats.innerHTML.includes('Minimum age-group coverage'));assert(dom.rows.innerHTML.includes('Partition-aware hull'));assert(!dom.rows.innerHTML.includes('undefined'));events['download:click']();count++;
}assert.equal(downloads,24);console.log('PASS R03 dashboard: '+count+' selection combinations and exports, default numerical readback')});
