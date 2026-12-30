'use strict';
const fs=require("node:fs"),vm=require("node:vm"),assert=require("node:assert/strict");
const html=fs.readFileSync('Roles_906.html','utf8'),src=html.match(/<script>([\s\S]+?)<\/script>/)[1];
const elements={};
for(const [,id] of html.matchAll(/ id="([^"]+)"/g)){assert(!elements[id]);elements[id]={value:0}}
elements.j.value=8;elements.dir.value=-1;
const context={document:{getElementById:id=>elements[id]}};
vm.runInNewContext(src,context);
let count=0;
for(const k of [0,1,2,5,10]){
  elements.k.value=k;elements.k.onchange();
  for(const s of [-1,1]){
    if(elements.dir.value!=s){elements.dir.value=s;elements.dir.onchange()}
    for(let j=0;j<13+2*k;j++){
      elements.j.value=j;elements.j.oninput();
      const {q,rows}=context.model(k,s,j);
      assert.equal(q,s===-1?j:12+2*k-j);
      assert.equal(elements.tick.textContent,'j = '+j);
      for(const z of rows){
        assert.equal(z.e,+(q===z.x+2));
        assert.equal(z.b,+(q===9));
        assert.equal(z.d,+(q===8)-(+[1,2,10].includes(q)));
        assert(elements.words.textContent.includes(z.state));
        if(q===8) {
          assert.equal(z.middle,({1:'537',3:'53A',5:'B3A'})[z.x]);
          assert(elements.grid.innerHTML.includes(z.middle));
        }
        count++;
      }
    }
    elements.merge.onclick();
    assert.equal(elements.j.value,s===-1?8:4+2*k);
  }
}
for(const [,id]of html.matchAll(/href="#([^"]+)"/g))assert(elements[id]);
assert(!html.includes('<!--PANEL-->') && !html.includes('class="math display"'));
console.log('UI PASS',count,'rows');
