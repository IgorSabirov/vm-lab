const fs=require("fs"),vm=require("vm"),assert=require("assert");
const html=fs.readFileSync(__dirname+'/REPORT.html','utf8'),els={};
for (const item of html.matchAll(/id="([^"]+)"/g)) {
  assert(!els[item[1]]);els[item[1]]={setAttribute(k,v){this[k]=v}};
}
els.index.value=22;
const context={document:{getElementById:id=>els[id]}};
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],context);
const expected={};
for(const line of fs.readFileSync(__dirname+'/data/traces.csv','utf8').trim().split('\n').slice(1)){
  const a=line.split(',');expected[[a[0],a[1],a[2]]]=[a[5],a[a.length-1]];
}
for (const [button,s,w]of [['back',-1,'DE'],['forward',1,'FF']]){
 els[button].onclick();
 for(let h=0;h<=48;h++){
   els.index.value=h;els.index.oninput();
   const frame=els.frame.innerHTML;
   const txt=Array.from(frame.matchAll(/<\/small>([1-3])<\/span>/g),x=>x[1]).join('');
   const a=expected[['7B',s,s*h]],b=expected[[w,s,s*h]];
   assert.equal(txt,a[0]+b[0]);assert(frame.includes(a[1])&&frame.includes(b[1]));
   assert.equal(els.prev.disabled,h===0);assert.equal(els.next.disabled,h===48);
 }
 els.init.onclick();assert.equal(els.index.value,'0');
 els.same.onclick();assert(els.verdict.textContent.includes('Совпали все 12'));
 els.read.onclick();assert(els.verdict.textContent.includes('Различий'));
 els.law.onclick();assert.equal(+els.index.value,s<0?23:26);
 els.prev.onclick();els.next.onclick();assert.equal(+els.index.value,s<0?23:26);
}
console.log("98 frame pairs, trits, geometry and controls OK");
