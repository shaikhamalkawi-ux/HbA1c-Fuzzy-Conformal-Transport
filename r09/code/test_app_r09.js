const {chromium}=require('playwright');const fs=require('fs'),path=require('path'),assert=require('assert');
(async()=>{const browser=await chromium.launch({headless:true,executablePath:process.env.CHROME_BIN||'/usr/bin/chromium',args:['--no-sandbox']});const results=[];
for(const viewport of [{width:1280,height:900},{width:390,height:844}]){
const page=await browser.newPage({viewport});const errors=[];page.on('pageerror',e=>errors.push(String(e)));
await page.goto('file://'+path.resolve(process.argv[2]||'R09/app/r09.html'));await page.waitForSelector('#compTable tbody tr');let checks=0;
const choices=async id=>page.locator('#'+id+' option').evaluateAll(a=>a.map(x=>x.value));
for(const c of await choices('compCohort'))for(const m of await choices('compModel'))for(const l of await choices('compLevel')){await page.selectOption('#compCohort',c);await page.selectOption('#compModel',m);await page.selectOption('#compLevel',l);assert.equal(await page.locator('#compTable tbody tr').count(),10);checks++}
await page.selectOption('#compCohort','NHANES III');await page.selectOption('#compModel','affine_fasting');await page.selectOption('#compLevel','0.9');
assert((await page.locator('#compTable').innerText()).includes('97.71%'));assert((await page.locator('#compTable').innerText()).includes('99.29%'));checks+=2;
await page.screenshot({path:'R09/QA/r09_comparison_'+viewport.width+'.png',fullPage:true});
await page.locator('[data-tab=simulation]').click();
for(const a of await choices('simNoise'))for(const t of await choices('simTrees'))for(const d of await choices('simDepth'))for(const l of await choices('simLevel')){await page.selectOption('#simNoise',a);await page.selectOption('#simTrees',t);await page.selectOption('#simDepth',d);await page.selectOption('#simLevel',l);assert.equal(await page.locator('#simTable tbody tr').count(),4);checks++}
await page.selectOption('#simNoise','0.15');await page.selectOption('#simTrees','1');await page.selectOption('#simDepth','3');await page.selectOption('#simLevel','0.9');assert((await page.locator('#simTable').innerText()).match(/75\.6[78]%/));checks++;
await page.screenshot({path:'R09/QA/r09_simulation_'+viewport.width+'.png',fullPage:true});
await page.locator('[data-tab=assay]').click();for(const c of await choices('assayCode'))for(const m of await choices('assayModel')){await page.selectOption('#assayCode',c);await page.selectOption('#assayModel',m);assert.equal(await page.locator('#assayTable tbody tr').count(),10);checks++}
await page.locator('[data-tab=external]').click();for(const c of await choices('externalCohort')){await page.selectOption('#externalCohort',c);assert.equal(await page.locator('#externalTable tbody tr').count(),3);checks++}
await page.locator('[data-tab=risk]').click();for(const c of await choices('riskCohort'))for(const m of await choices('riskModel')){await page.selectOption('#riskCohort',c);await page.selectOption('#riskModel',m);assert.equal(await page.locator('#riskTable tbody tr').count(),3);checks++}
await page.locator('[data-tab=union]').click();for(const m of await choices('unionModel'))for(const s of await choices('unionScenario')){await page.selectOption('#unionModel',m);await page.selectOption('#unionScenario',s);assert.equal(await page.locator('#unionTable tbody tr').count(),1);checks++}
await page.locator('[data-tab=nh]').click();assert.equal(await page.locator('#nhTable tbody tr').count(),8);checks++;
await page.locator('[data-tab=resampling]').click();for(const c of await choices('bootCohort'))for(const m of await choices('bootModel'))for(const met of await choices('bootMetric')){await page.selectOption('#bootCohort',c);await page.selectOption('#bootModel',m);await page.selectOption('#bootMetric',met);assert.equal(await page.locator('#bootTable tbody tr').count(),8);checks++}
await page.selectOption('#bootCohort','NHANES III');await page.selectOption('#bootModel','affine_fasting');await page.selectOption('#bootMetric','score');assert((await page.locator('#bootTable').innerText()).includes('-0.408'));assert((await page.locator('#bootTable').innerText()).includes('499'));checks+=2;
await page.screenshot({path:'R09/QA/r09_resampling_'+viewport.width+'.png',fullPage:true});
await page.locator('[data-tab=methods]').click();assert(await page.locator('#methods').isVisible());checks++;
assert.equal(errors.length,0);assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));results.push({viewport,checks,errors});await page.close()}
await browser.close();console.log(JSON.stringify(results,null,2))})().catch(e=>{console.error(e);process.exit(1)})
