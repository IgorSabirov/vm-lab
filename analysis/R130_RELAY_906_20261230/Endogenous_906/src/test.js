const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const h=fs.readFileSync('Endogenous_906.html','utf8'),src=h.match(/<script>([\s\S]*?)<\/script>/)[1];
const DOM={}; for(const x of h.matchAll(/id="(.*?)"/g))DOM[x[1]]={value:'0'};
DOM.word.value='130320';DOM.direction.value='-';
const context={document:{getElementById:id=>DOM[id]}};vm.createContext(context);vm.runInContext(src,context);
const rows=fs.readFileSync('out/renaming.csv','utf8').trim().split('\n').slice(1).map(l=>l.split(',').map(Number));
let checks=0;
for(const s of ['-','+'])for(const b of [0,1,2]){
 let t=context.rowsOf('130320',s,b);
 for(const [d,j,D,Y,...events]of rows)if(d===(s==='-'?-1:1)){
    let v=t[j];assert.ok(v.D===d*D&&v.Y===Y&&v.E===events[b]&&v.c*v.E===events[b+3]);checks++;
 }
}
for(const s of ['-','+'])for(const w of ['130320','41BA209','6015728','7BC','FCC','3312','6129']){
 DOM.word.value=w;DOM.direction.value=s;DOM.word.onchange();
 for(const j of [0,1,42,43,44,95]){
  DOM.when.value=j;DOM.when.oninput();assert.equal(DOM.window.innerHTML.match(/<tr/g).length,9);
  assert.ok(!DOM.window.innerHTML.includes('undefined'));
 }
}
console.log(checks,'signed tagged E02 readings and 84 visible windows checked')
