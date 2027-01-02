const fs=require('fs'),vm=require('vm'),assert=require('assert/strict');
const html=fs.readFileSync('Now906.html','utf-8');
const src=html.split('<script>')[1].split('</script>')[0];
function make(){return {value:6,children:[],setAttribute(k,v){this[k]=v},appendChild(b){this.children.push(b)}}}
const ids={};for(const m of html.matchAll(/ id="([^"]+)"/g)){assert(!ids[m[1]]);ids[m[1]]=make()}
const document={getElementById(k){return ids[k]},createElement:make};
const ctx=vm.createContext({document});
vm.runInContext(src,ctx);
let checked=0;
for(const n of [4,5,6,8,12,32,128]){
 ids.size.value=n; ids.size.onchange();
 for(const law of ['G','S']){
  ids['law'+law].onclick();
  for(const btn of ids.phases.children){
   btn.onclick();assert.equal(ids.now.textContent,n);
   const nums=Array.from(ids.mat.innerHTML.matchAll(/<td[^>]*>(\d+)<\/td>/g),x=>+x[1]);
   const a=law==='S'?[0,1,1,2,1,9*n-6,1,9*n-4,1,1,0,2,2,9*n-4,2,9*n]:[0,2,0,2,1,9*n-7,2,9*n-4,1,1,0,2,2,9*n-4,2,9*n];
   assert.deepEqual(nums,a);
   if(btn.textContent==='3')assert.equal(ids.prev.textContent,law==='S'?n-1:n);
   if(btn.textContent==='F')assert.equal(ids.prev.textContent,law==='G'?n-1:n);
   if(btn.textContent==='12')assert.equal(ids.next.textContent,n-1);
   assert.equal((ids.mat.innerHTML.match(/"active"/g)||[]).length,1);checked++;
  }
 }
}
console.log("JS OK",checked,"configurations; offline DOM test");
