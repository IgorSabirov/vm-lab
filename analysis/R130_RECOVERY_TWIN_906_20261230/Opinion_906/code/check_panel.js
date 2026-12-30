'use strict';
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const src=fs.readFileSync('Opinion_906.html','utf8');
for (const [,key] of src.matchAll(/href="#([^"]+)"/g))assert(src.includes('id="'+key+'"'));
class Node{
 constructor(id){this.id=id;this.children=[];this.dataset={};this.value='6';this.hidden=true}
 setAttribute(k,v){this[k]=v}
 replaceChildren(){this.children=[]}
 append(...children){this.children.push(...children)}
}
let nodes={};for(let [,id]of src.matchAll(/ id="([^"]+)"/g))nodes[id]=new Node(id);
const buttons=Array.from(src.matchAll(/data-t="([^"]+)"/g),([s,t])=>Object.assign(new Node('btn'),{dataset:{t}}));
const document={getElementById:k=>nodes[k],createElement:t=>new Node(t),querySelectorAll:()=>buttons};
vm.runInNewContext(src.match(/<script>([\s\S]*?)<\/script>/)[1],{document});
assert(!nodes.panel.hidden);
let cycles=0;
for(let mode=0;mode<2;++mode){
 for(let t=-8;t<=8;t++){
  nodes.time.value=String(t);nodes.time.oninput();let arr=nodes.show.children;
  assert.equal(arr.length,12);
  for(let i=0;i<4;i++)assert.equal(arr[3*i+1].children.length,Number(arr[3*i+2].textContent));
  assert(nodes.answer.textContent.includes('Y — геометрия сохранена'));
  assert.equal(nodes.answer.textContent.includes('X — геометрия изменилась'), t<=-3 || t>=7);
  if(!mode&&t==6)assert.deepStrictEqual([arr[4].children[6].textContent,arr[10].children[6].textContent],['3','7']);
  cycles++;
 }
 for(const b of buttons){b.onclick();assert.equal(nodes.time.value,b.dataset.t)}
 nodes.switch.onclick();
}
console.log(cycles+' interactive states checked with DOM stubs, anchors OK');
