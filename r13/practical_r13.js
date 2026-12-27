/* Research-only exact image for affine bands or right-closed tree cells. */
"use strict";
const R13 = (() => {
 const number=(x,k)=>{if(x===undefined||x===null||String(x).trim()==="")throw Error("Missing "+k);const y=Number(x);if(!Number.isFinite(y))throw Error("Invalid "+k);return y};
 const opt=(x,k)=>x==null||String(x).trim()===""?null:number(x,k);
 const merge=(s)=>{const out=[];for(const [a,b] of s.sort((x,y)=>x[0]-y[0])){if(out.length&&a<=out.at(-1)[1])out.at(-1)[1]=Math.max(b,out.at(-1)[1]);else out.push([a,b])}return out};
 function audit(row,model,thresholds){
  const v=number(row.alternative,"alternative"),a=number(row.lower_radius_pct,"lower_radius_pct")/100,b=number(row.upper_radius_pct,"upper_radius_pct")/100;
  if(!(v>0&&a>=0&&a<1&&b>=0))throw Error("Use a positive report, 0 ≤ lower radius < 100%, upper radius ≥ 0%");
  const lo=v/(1+b),hi=v/(1-a);if(!(lo>0&&Number.isFinite(hi)))throw Error("Non-finite feasible support");
  const ref=opt(row.reference,"reference"),obs=opt(row.outcome,"outcome");
  if(ref!==null&&ref<=0)throw Error("Reference report must be positive");
  let cells=[];
  if(model.kind==="tree"){cells=model.cells.filter(c=>hi>c.lo&&(c.hi===null||lo<=c.hi)).map(c=>[c.lower,c.upper])}
  else {const m=number(model.slope,"slope"),c=number(model.intercept,"intercept"),q=number(model.q,"half-width");if(q<0)throw Error("Half-width must be nonnegative");const x=m*lo+c,y=m*hi+c;cells=[[Math.min(x,y)-q,Math.max(x,y)+q]]}
  if(!cells.length||cells.some(c=>!c.every(Number.isFinite)))throw Error("No finite prediction image");
  const union=merge(cells),cat=[];
  if(thresholds){const [s,t]=thresholds;if(!(Number.isFinite(s)&&Number.isFinite(t)&&s<t))throw Error("Thresholds must be strictly increasing");for(const [l,u] of union){if(l<s)cat.push("below first");if(u>=s&&l<t)cat.push("between cuts");if(u>=t)cat.push("at/above second")}}
  const categories=[...new Set(cat)];
  return {label:String(row.label??""),lo,hi,union,categories,decision:thresholds?(categories.length===1?categories[0]:"withhold (multiple categories)"):"not requested",reference_in:ref===null?null:lo<=ref&&ref<=hi,outcome_in:obs===null?null:union.some(([l,u])=>l<=obs&&obs<=u)};
 }
 function csv(s){
  s=s.replace(/^\uFEFF/,"");const rows=[];let row=[],cell="",quote=false;
  for(let i=0;i<s.length;i++){const c=s[i];if(quote){if(c==='"'&&s[i+1]==='"'){cell+='"';i++}else if(c==='"')quote=false;else cell+=c}else if(c==='"'&&cell==="")quote=true;else if(c===','){row.push(cell);cell=""}else if(c==='\n'||c==='\r'){if(c==='\r'&&s[i+1]==='\n')i++;row.push(cell);rows.push(row);row=[];cell=""}else cell+=c}
  if(quote)throw Error("Unclosed CSV quotation");row.push(cell);rows.push(row);return rows.filter(r=>r.some(x=>x!==""));
 }
 const columns=["label","alternative","lower_radius_pct","upper_radius_pct","reference","outcome"];
 function records(rows){if(rows.length<2||rows.length>10001)throw Error("File must contain 1–10,000 data rows");let h=rows[0].map(x=>String(x).trim().toLowerCase());for(const k of columns.slice(1,4))if(!h.includes(k))throw Error("Missing column: "+k);if(new Set(h).size!==h.length)throw Error("Duplicate header");return rows.slice(1).map(r=>Object.fromEntries(columns.map(k=>[k,r[h.indexOf(k)]??""])))}
 function csvOut(rows){const esc=v=>'"'+String(v??"").replaceAll('"','""')+'"';return [["label","feasible_lower","feasible_upper","exact_union","decision","reference_in","outcome_in"],...rows.map(r=>[(/^[=+@\-\t\r\n]/.test(r.label)?"'":"")+r.label,r.lo,r.hi,JSON.stringify(r.union),r.decision,r.reference_in,r.outcome_in])].map(r=>r.map(esc).join(",")).join("\r\n")}
 async function xlsx(buffer){
  // Bounded ZIP central directory reader; first worksheet, text/numeric values only.
  const u=new Uint8Array(buffer),d=new DataView(buffer);if(u.length>5e6)throw Error("File exceeds 5 MB");
  let e=-1;for(let i=u.length-22;i>=Math.max(0,u.length-65557);i--)if(d.getUint32(i,true)===0x06054b50){e=i;break}
  if(e<0)throw Error("Invalid XLSX ZIP");
  let n=d.getUint16(e+10,true),p=d.getUint32(e+16,true);if(n>1000)throw Error("Too many ZIP entries");
  const map=new Map(),dec=new TextDecoder();let total=0;
  for(let k=0;k<n;k++){if(d.getUint32(p,true)!==0x02014b50)throw Error("Invalid ZIP directory");const flags=d.getUint16(p+8,true),method=d.getUint16(p+10,true),size=d.getUint32(p+20,true),raw=d.getUint32(p+24,true),nl=d.getUint16(p+28,true),xl=d.getUint16(p+30,true),cl=d.getUint16(p+32,true),off=d.getUint32(p+42,true);const name=dec.decode(u.subarray(p+46,p+46+nl));total+=raw;if(total>20e6||flags&1||raw>10e6)throw Error("Unsupported or oversized ZIP");map.set(name,{method,size,raw,off});p+=46+nl+xl+cl}
  async function file(name){const z=map.get(name);if(!z)throw Error("Missing workbook component "+name);const o=z.off;if(d.getUint32(o,true)!==0x04034b50)throw Error("Invalid ZIP local header");const a=o+30+d.getUint16(o+26,true)+d.getUint16(o+28,true);if(a+z.size>u.length)throw Error("Truncated ZIP");let b=u.slice(a,a+z.size);if(z.method===8){const reader=new Blob([b]).stream().pipeThrough(new DecompressionStream("deflate-raw")).getReader();let chunks=[],length=0;while(true){const {value,done}=await reader.read();if(done)break;length+=value.length;if(length>z.raw||length>10e6){await reader.cancel();throw Error("ZIP size mismatch")}chunks.push(value)}b=new Uint8Array(length);let k=0;for(const chunk of chunks){b.set(chunk,k);k+=chunk.length}}else if(z.method!==0)throw Error("Unsupported ZIP compression");if(b.length!==z.raw)throw Error("ZIP size mismatch");const str=dec.decode(b);if(/<!DOCTYPE/i.test(str))throw Error("Unsupported XML declaration");const xml=new DOMParser().parseFromString(str,"application/xml");if(xml.querySelector("parsererror"))throw Error("Invalid workbook XML");return xml}
  const tags=(x,tag)=>[...x.getElementsByTagNameNS("*",tag)];const workbook=await file("xl/workbook.xml"),rels=await file("xl/_rels/workbook.xml.rels"),first=tags(workbook,"sheet")[0];if(!first)throw Error("No worksheet");const rid=first.getAttributeNS("http://schemas.openxmlformats.org/officeDocument/2006/relationships","id")||first.getAttribute("r:id");const rel=tags(rels,"Relationship").find(r=>r.getAttribute("Id")===rid);if(!rel||rel.getAttribute("TargetMode")==="External")throw Error("No local worksheet");const target=rel.getAttribute("Target");let path=target.startsWith("/")?target.slice(1):"xl/"+target;if(path.includes(".."))throw Error("Unsupported worksheet path");
  let shared=[];if(map.has("xl/sharedStrings.xml"))shared=tags(await file("xl/sharedStrings.xml"),"si").map(s=>tags(s,"t").map(t=>t.textContent).join(""));
  const sheet=await file(path),rows=[];for(const r of tags(sheet,"row")){if(rows.length>=10001)throw Error("Too many rows");let row=[];for(const c of tags(r,"c")){if(tags(c,"f").length)throw Error("Formulas are not accepted; paste values");const addr=c.getAttribute("r")||"";const letters=addr.match(/^[A-Z]+/)?.[0];if(!letters)throw Error("Invalid cell address");let k=0;for(const l of letters)k=26*k+l.charCodeAt(0)-64;if(k>128)throw Error("Too many columns");let t=c.getAttribute("t"),v=tags(c,"v")[0]?.textContent??"";if(t==="s"){v=shared[Number(v)];if(v===undefined)throw Error("Invalid shared string")}else if(t==="inlineStr")v=tags(c,"t").map(x=>x.textContent).join("");else if(t==="e")throw Error("Excel error cell");row[k-1]=v}if(row.some(x=>x!==""))rows.push(Array.from({length:row.length},(_,i)=>row[i]??""))}
  return rows;
 }
 return {audit,csv,records,csvOut,xlsx,columns};
})();
if(typeof module!=="undefined")module.exports=R13;
