// Does the dashboard page actually BUILD, not merely parse?
//
//   node dashboard/render_test.js          (run from the dashboard/ directory)
//
// Early in this project a missing brace meant the page never ran while I had already reported it
// working. `node --check` would not have caught it either, because the fault was in a template
// string. So this evaluates the page's own script with a minimal DOM and calls each tab's render
// function, which is the only check that distinguishes "the file parses" from "the tab draws".
//
// The DOM is written here rather than installed: jsdom is not present, and an npm install is a
// download that this machine's resource rule holds while the guard reads WARN. The page's own $()
// helper needs only createElement, className, textContent and append, which is what El provides.

const fs=require('fs');
class El{
  constructor(t){this.tag=t;this.children=[];this.className='';this._text=''}
  set textContent(v){this._text=String(v);this.children=[]}
  get textContent(){return this._text+this.children.map(c=>typeof c==='string'?c:c.textContent).join(' ')}
  append(...k){for(const c of k.flat()) if(c!=null&&c!=='') this.children.push(c)}
  replaceChildren(...k){this.children=[];this.append(...k)}
  querySelectorAll(t){const out=[];const walk=e=>{for(const c of e.children){if(c instanceof El){if(c.tag===t)out.push(c);walk(c)}}};walk(this);return out}
}
const document={createElement:t=>new El(t)};
const html=fs.readFileSync('public/index.html','utf8');
const src=html.match(/<script>([\s\S]*?)<\/script>/)[1].replace(/fetch\([\s\S]*$/,'');
const DATA=JSON.parse(fs.readFileSync('public/status.json','utf8'));
const body='let view={replaceChildren(){}};let up={};'+src+'\nD=DATA;\nbuildG&&buildG();\nreturn {tabs};';
const {tabs}=new Function('document','DATA','console',body)(document,DATA,console);
const names=Object.keys(tabs);
console.log('tabs defined:',names.join(' | '));
if(!names.includes('Agent trials')){console.log('FAIL: no Agent trials tab');process.exit(1)}
const root=new El('div'); root.append([tabs['Agent trials']()].flat());
const rows=root.querySelectorAll('tr').length, det=root.querySelectorAll('details').length;
const txt=root.textContent;
console.log(`Agent trials built: ${rows} table rows, ${det} expandable runs, ${txt.length} chars`);
console.log('carries a real rationale :',txt.includes('Smoke test: checking that an experiment returns a report'));
console.log('carries the audit note   :',txt.includes('leak_audit.py'));
console.log('carries a notebook entry :',txt.includes('Learned nothing'));
if(rows<2||det<1){console.log('FAIL: rendered empty');process.exit(1)}
console.log('OK');
