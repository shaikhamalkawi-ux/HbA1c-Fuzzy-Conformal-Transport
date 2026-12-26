const {chromium}=require('playwright');const fs=require('fs'),path=require('path'),assert=require('assert');
(async()=>{let browser=await chromium.launch({headless:true,executablePath:process.env.CHROME_BIN||'/usr/bin/chromium',args:['--no-sandbox']});
let results=[];for(const viewport of [{width:1280,height:900},{width:390,height:844}]){const page=await browser.newPage({viewport});let errors=[];page.on('pageerror',e=>errors.push(String(e)));await page.goto('file://'+path.resolve(process.argv[2]||'R07/app/r07.html'));await page.waitForSelector('#externalTable tbody tr');
let checks=0;for(const value of await page.locator('#externalCohort option').evaluateAll(a=>a.map(x=>x.value))){await page.selectOption('#externalCohort',value);assert.equal(await page.locator('#externalTable tbody tr').count(),3);checks++}
await page.locator('[data-tab=risk]').click();for(let c of await page.locator('#riskCohort option').evaluateAll(a=>a.map(x=>x.value))){await page.selectOption('#riskCohort',c);for(let m of await page.locator('#riskModel option').evaluateAll(a=>a.map(x=>x.value))){await page.selectOption('#riskModel',m);assert.equal(await page.locator('#riskTable tbody tr').count(),3);checks++}}
await page.locator('[data-tab=union]').click();for(let m of await page.locator('#unionModel option').evaluateAll(a=>a.map(x=>x.value))){await page.selectOption('#unionModel',m);for(let s of await page.locator('#unionScenario option').evaluateAll(a=>a.map(x=>x.value))){await page.selectOption('#unionScenario',s);assert.equal(await page.locator('#unionTable tbody tr').count(),1);checks++}}
await page.locator('[data-tab=nh]').click();assert.equal(await page.locator('#nhTable tbody tr').count(),8);checks++;
await page.locator('[data-tab=methods]').click();assert.equal(await page.locator('#methods').isVisible(),true);checks++;
await page.locator('[data-tab=external]').click();assert.equal(await page.locator('#external').isVisible(),true);
assert.equal(errors.length,0);assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));
let screenshot='R07/QA/app_'+viewport.width+'.png'; await page.screenshot({path:screenshot,fullPage:true});results.push({viewport,checks,errors,screenshot});await page.close()}
await browser.close();console.log(JSON.stringify(results,null,2))})().catch(e=>{console.error(e);process.exit(1)})
