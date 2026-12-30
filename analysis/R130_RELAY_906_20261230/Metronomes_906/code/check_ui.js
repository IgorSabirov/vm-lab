// Test the embedded program offline with a minimal set of form elements.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync(__dirname+'/../Metronomes_906.html','utf8');
const ids=[...html.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);
assert.equal(ids.length,new Set(ids).size);
for(const [,id] of html.matchAll(/href="#([^"]+)"/g)) assert(ids.includes(id));
const parts={};
const context=vm.createContext({document:{getElementById(id){return parts[id]??=( {checked:true,innerHTML:'',value:({ring:'2330',dir:'1',one:'1',two:'5',size:'4'})[id]} );}},assert});
const script=html.split('<script>')[1].split('</script>')[0];
vm.runInContext(script,context);
vm.runInContext(`
assert.equal(arr.length,7);
assert(el('laws').innerHTML.includes('213 / 231'));
assert(el('readout').innerHTML.includes('1 0'));
for (const ring of arr) for (const sign of ['1','-1']) {
 el('ring').value=ring;el('dir').value=sign;rates();
 assert.equal((el('rates').innerHTML.match(/<td>/g)||[]).length,36);
 for(const r of B.filter(v=>v.sign===sign&&v.word===ring)){
  const cells=el('rates').innerHTML.split('<tr><td>'+r.rule+'</td>')[1].split('</tr>')[0];
  assert(cells.includes(r.mode==='period'?'Период '+r.b:r.coefficient))
 }
}
for(let i=0;i<32;i++){
 Object.keys(names).forEach((k,j)=>el(k).checked=!!(i & (1<<j)));laws();
 let n=(el('laws').innerHTML.match(/<code>/g)||[]).length;
 if(!i)assert.equal(n,36);
 if(i===31)assert.equal(n,1);else assert(n>1)
}
for (const x of ['1','5'])for (const y of ['1','5'])for(let d=1;d<=100;d++){
 el('one').value=x;el('two').value=y;el('size').value=d;hidden();
 let h=el('readout').innerHTML;
 assert(h.includes('heat">'+Number(x==='1')+' '+Number(y==='1')+'</b>'));
 assert(h.includes((2n**BigInt(2*d)).toLocaleString('ru-RU')));
}
`,context);
console.log('OK. Static ids and anchors, 14 comparisons (84 cells), 32 filter combinations, 400 preparations and sizes. Node VM with form stubs, no visual rendering.');
