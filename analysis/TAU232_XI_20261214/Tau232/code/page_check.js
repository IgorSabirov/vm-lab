'use strict'
const fs = require('node:fs'), vm = require('node:vm'), path = require('node:path'), assert = require('node:assert/strict');
const file = p => fs.readFileSync(path.resolve(__dirname,'..',p),'utf8');
const page = file('Tau232.html'), js = page.split('<script>')[1].split('</script>')[0];
function item(id){return {id,children:[],dataset:{},append(x){this.children.push(x)},setAttribute(k,v){this[k]=v}}}
const ids = Object.fromEntries(Array.from(page.matchAll(/ id="(.*?)"/g),m=>[m[1],item(m[1])]));
const c = vm.createContext({document:{getElementById(id){assert.ok(id in ids);return ids[id]},createElement:item},Option:function(label,value){this.label=label;this.value=value}});
vm.runInContext(js,c);
assert.equal(ids.preset.children.map(v=>v.children.length).join(), '3,120,32');
const rows = f=>file('runs/primary/'+f+'.csv').trim().split(/\r?\n/).slice(1).map(s=>s.split(','));
const words=rows('old10');
assert.equal(words.length,1024);
for (const [s,t,,old,e,p,f] of words){
 let k=c.classify(s);assert.equal(k.t===Infinity?-1:k.t,Number(old));assert.equal(Number(t),Number(old));
 assert.equal(k.e,Number(e));assert.equal(k.p,Number(p));assert.equal(k.a[k.e],f);
}
const detail=rows('n10_n12');
assert.equal(detail.length,620);
for(const [n,s,j,self,shift,e,p,x,y,t] of detail){
 let k=c.classify(s);assert.equal(k.t,Infinity);assert.equal(k.join===Infinity?-1:k.join,Number(t));assert.equal(c.shift(s),Number(shift));
 c.show(s);ids.last.onclick();assert.equal(ids.b1.textContent,0);assert.equal(ids.b2.textContent,0);ids.start.onclick();
}
for(const g of ids.preset.children.slice(1))for(const o of g.children){
 ids.preset.onchange({target:o});assert.equal(ids.word.value,o.value);assert.equal(ids.tau.textContent,'∞');
}
ids.eg.children[3].onclick();ids.last.onclick();assert.ok(ids.status.textContent.includes('нельзя'));
ids.eg.children[4].onclick();ids.forward.onclick();assert.ok(ids.status.textContent.includes('совпадают'));
ids.back.onclick();assert.ok(ids.status.textContent.includes('нельзя'));
ids.word.value='0000110111';ids.entry.onsubmit({preventDefault(){}});assert.equal(ids.tau.textContent,1);
for(let n=1;n<=100;n++)for(let h=0;h<10;h++)c.show(Array.from({length:n},(_,i)=>String((i*h+Math.floor(i/(h+1)))%2)).join(''));
console.log('PASS: DOM stub, 1024 words, 620 histories, 152 menu options, controls, inputs of length 1..100. No layout checked.');
