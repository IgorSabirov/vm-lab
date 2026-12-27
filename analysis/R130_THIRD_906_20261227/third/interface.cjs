'use strict';
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(__dirname+'/Third_906.html','utf8');
let nodes={},btns=[];
for(const m of html.matchAll(/ id="([^"]+)"/g)){
 assert(!nodes[m[1]]);
 nodes[m[1]]={setAttribute(k,v){this[k]=v}};
}
for(const m of html.matchAll(/data-t="([^"]+)"/g)){
 btns.push({dataset:{t:m[1]},classList:{toggle(k,v){this[k]=v}}});
}
const ctx={document:{getElementById:id=>nodes[id],querySelectorAll:()=>btns}};
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],ctx);
assert.equal(nodes.step.value,'8');
for(let t=-22;t<=17;t++){
 nodes.step.value=String(t);nodes.step.oninput();
 assert.equal(nodes.time.textContent,'t = '+t);
 for(let i=0;i<2;i++){
  let item=nodes[i?'right':'left'];
  const c=[...item.innerHTML.matchAll(/class="s([0-3])"/g)].map(m=>Number(m[1]));
  assert.equal(c.length,256);
  const k=c.filter(x=>x>0).length;
  assert.equal(nodes[i?'numR':'numL'].textContent,'Непустых клеток '+k);
  if(t===0) assert.equal(k,6);
  if([8,-13].includes(t))assert.equal(k,9);
  if([17,-22].includes(t))assert.equal(k,i?6:9);
 }
}
assert.equal(btns.length,5);
for(let b of btns){b.onclick();assert.equal(nodes.step.value,b.dataset.t);assert(b.classList.active)}
nodes.next.onclick();assert.equal(nodes.step.value,17);assert(nodes.next.disabled);
nodes.prev.onclick();assert.equal(nodes.step.value,16);
btns[0].onclick();nodes.prev.onclick();assert.equal(nodes.step.value,-22);assert(nodes.prev.disabled);
console.log('PASS 40 positions, 80 boards, presets and limits');
