const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('Balance_906.html','utf8');
const ids={},document={getElementById:id=>ids[id]};
for (const e of html.matchAll(/ id="([^"]+)"/g)){
  assert(!ids[e[1]]);
  ids[e[1]]={addEventListener(x,f){this.cb=f}};
}
for(const h of html.matchAll(/href="#([^"]+)"/g))assert(ids[h[1]]);
const choices={};
for (const e of html.matchAll(/<select id="([^"]+)">([\s\S]+?)<\/select>/g)){
  choices[e[1]]=[...e[2].matchAll(/value="([^"]+)"/g)].map(v=>v[1]);
  ids[e[1]].value=e[2].match(/value="([^"]+)" selected/)[1];
}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
assert(ids.px.textContent.includes('Z⁻ = 1 ⊕ u ⊕ v'));
assert(ids.answers.innerHTML.includes('048C15D92EA6FB73'));
let pairs=0, unique=[];
for(const w of choices.weights){
 ids.weights.value=w;ids.weights.cb();
 if(ids.lv.textContent.includes('единственный закон'))unique.push(w);
 assert(ids.g.textContent && ids.gz.textContent && !ids.g.textContent.includes('undefined'));
}
assert.deepStrictEqual(unique,['2204','2222','2240']);
for (const model of choices.model)for(const n of choices.size)for(const f of choices.family){
 ids.model.value=model;ids.size.value=n;ids.family.value=f;ids.model.cb();
 assert.equal((ids.pr.innerHTML.match(/<mark>/g)||[]).length,8);
 if(n%2==1 && model=='G')assert(ids.px.textContent.endsWith('= '+(f==='2222'?'1':'0')) && ids.px.textContent.includes('Z⁺ = u ⊕ v'));
 pairs++;
}
assert(pairs==192 && choices.weights.length==147);
console.log(pairs,'pair settings,',choices.weights.length,'load settings checked');
for(const s of choices.slice)for(const v of choices.obs){
 ids.slice.value=s;ids.obs.value=v;ids.obs.cb();
 const val=v==='Φ, V и F'?'1':s==='Все' && v==='Φ и V'?'0,5':'0';
 assert(ids.amount.textContent.includes('информация '+val+' бит.'));
}
console.log('8 choices of local information checked');
