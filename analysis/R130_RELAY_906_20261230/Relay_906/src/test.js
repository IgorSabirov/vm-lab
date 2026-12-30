'use strict';
const fs=require('node:fs'),vm=require("node:vm"),assert=require('node:assert/strict');
const html=fs.readFileSync('Relay_906.html','utf8'),body=html.match(/<script>([\s\S]+?)<\/script>/)[1];
const el={};
for(const [,id] of html.matchAll(/ id="([^"]+)"/g)){assert(!el[id]);el[id]={value:0}}
el.j.value=10;el.sign.value=-1;
const context={document:{getElementById:id=>el[id]}};
vm.runInNewContext(body,context);
let count=0;
for(const s of [1,-1]){
 el.sign.value=s;el.sign.onchange();
 for(let j=0;j<70;j++){
    el.j.value=j;el.j.oninput();
    assert.equal(el.tick.textContent,'j = '+j);
    const m=el.message.textContent;
    if(s===-1)assert(m.includes('Y₂ — 1 из 3'));
    if(s===1 && j===41)assert(m.includes('Y₂ — 3 из 3'));
    assert.equal(m.includes('31 — 3 из 3'),j>=(s<0?9:4));
    for(const d of [-2,0,2]){
      const v=vm.runInNewContext('series('+s+','+d+')['+j+']',context);
      assert(el.values.textContent.includes(v.masks));
      assert.equal(v.q13,[...v.masks].filter(c=>c==='B').length);
      assert.equal(v.q31,[...v.masks].filter(c=>c==='7').length);
      if(s===-1 && j===10)assert.equal(v.A3,1+d/2);
      count++;
    }
 }
 el.early.onclick();assert.equal(el.j.value,s<0?7:2);
}
el.mark.onclick();assert.equal(el.j.value,10);assert.equal(el.sign.value,-1);
for(const [,i] of html.matchAll(/href="#([^"]+)"/g))assert(el[i]);
assert(!html.includes('<!--PANEL-->') && !html.includes('class="math display"'));
console.log('Tested rows',count);
