// A headless test of the controls, using a minimal DOM stub. No layout engine.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('XiBirth.html','utf8');
const script=html.split('<script>')[1].split('</script>')[0];
const ids=Object.fromEntries([...html.matchAll(/ id="([^"]+)"/g)].map(m=>[m[1],{}]));
ids.step.value=3;ids.mode.value='seed';
const c={document:{getElementById:k=>ids[k]}};
vm.createContext(c);vm.runInContext(script,c);
const rows=JSON.parse(JSON.stringify(vm.runInContext('data',c)));
assert.equal(Object.keys(rows).length,6);
let count=0;
for (const [name,run] of Object.entries(rows)){
 ids.mode.value=name;ids.mode.onchange();
 for(let t=0;t<=48;t++){
  ids.step.value=t;ids.step.oninput();
  assert.equal(ids.time.textContent,'Такт '+t);
  assert.equal(ids.prev.disabled,t===0);assert.equal(ids.next.disabled,t===48);
  assert(ids.timeline.innerHTML.includes('data-t="'+t+'" class="row sel"'));
  assert(!ids.grid.innerHTML.match(/undefined|NaN/));assert(ids.story.textContent.length>2);
  for (let side=0;side<=1;side++){
   const sel=ids.timeline.innerHTML.split('class="row sel"')[1].split('</button>')[0];
   const shown=[...sel.matchAll(/<span.*?>(.)<\/span>/g)].map(m=>m[1]).join('').replaceAll('−','-');
   assert.equal(shown,run[t][3+side]);ids.layer.onclick();count++;
  }
 }
}
ids.timeline.onclick({target:{closest:()=>({dataset:{t:'13'}})}});
assert.equal(ids.step.value,13);ids.next.onclick();assert.equal(ids.step.value,14);
ids.prev.onclick();assert.equal(ids.step.value,13);
console.log('OK: '+count+' timeline states, six modes, both layers, clicks, previous, next. No browser rendering test.');
