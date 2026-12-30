const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(__dirname+'/REPORT.html','utf8');
const element=()=>({children:[],appendChild(x){this.children.push(x)},setAttribute(k,v){this[k]=v}});
const els={};
for (const match of html.matchAll(/id="([^"]+)"/g)){assert(!els[match[1]]);els[match[1]]=element()}
const document={createElement:element,getElementById:id=>els[id]};
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],{document});
const source=fs.readFileSync(__dirname+'/data/rhythm49.csv','utf8').trim().split('\n').slice(1).map(line=>line.split(','));
assert.equal(els.choose.children.length,49);
for(const s of [1,-1]){
 els[s===1?'plus':'minus'].onclick();
 for(const b of els.choose.children){
  b.onclick();let w=b.innerHTML.slice(0,2),r=source.find(q=>q[0]==w && +q[1]==s);
  const view=els.detail.innerHTML;
  assert(view.includes('09'+w[0]+'609'+w[1]+'6'));
  assert(view.includes('H = '+r[3]));
  assert(view.includes(r[2]));
  assert(view.includes(r[6]+' → '+r[7])&&view.includes(r[7]+' → '+r[8]));
  assert.equal((view.match(/Совпали/g)||[]).length,Number(r[9])+Number(r[10]));
  assert.equal(els.choose.children.filter(q=>q['aria-pressed']=='true').length,1);
 }
}
console.log('98 selected states, colours, lengths, outcomes and alerts OK');
