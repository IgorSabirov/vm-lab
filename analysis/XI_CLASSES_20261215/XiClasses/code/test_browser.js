const vm=require('node:vm'),fs=require('node:fs'),assert=require('node:assert');
const html=fs.readFileSync('XiClasses.html','utf8'),code=html.split('<script>')[1].split('</script>')[0];
const stub={};
const document={getElementById(k){return stub[k]??=( {value:'-0+0',textContent:'',innerHTML:'',parentElement:{parentElement:{}},appendChild(b){(this.buttons??=[]).push(b)}} )},createElement(){return {}}};
let cx={document};vm.createContext(cx);vm.runInContext(code,cx);
const names=['n4_opposite','n4_adjacent','n4_blank','n6_opposite','n7_same_B','n8_same_M','n8_same_field','n12_opposite'];
for(let i=0;i<names.length;i++){
  stub.samples.buttons[i].onclick();
  let data=vm.runInContext("state.results.map(r=>[r.h,fmt(r.B),fmt(r.M),fmt(r.L),r.P,r.mu,r.first,+r.stationary,signs(r.anchor[0],r.anchor[1],state.n),signs(r.anchor[2],r.anchor[3],state.n)])",cx);
  let lines=fs.readFileSync('tables/'+names[i]+'.csv','utf8').trim().split('\n').slice(1);
  assert.equal(lines.length,data.length);lines.forEach((line,j)=>{
    let v=line.match(/(?:"[^"]*"|[^,]*)(?=,|$)/g);
    let fields=line.split(/,(?=(?:[^"]*"[^"]*")*[^"]*$)/).map(s=>s.replace(/"/g,'').replace('{}','∅'));
    let key=[j,...[9,10,11,13,12,7,4,14,15].map(k=>fields[k])];
    assert.equal(data[j].join('|'),key.join('|'))
  });
  if(i===2){stub.next.onclick();assert(stub.page.textContent.startsWith('33–'));stub.prev.onclick()}
  console.log(names[i],data.length,'passed');
}
stub.g.value='xyz?';stub.samples;vm.runInContext('run()',cx);assert(stub.result.hidden===true);
for(let n of [3,4,5]){
 let ct=0;
 for(const row of fs.readFileSync('data/classes_'+n+'.csv','utf8').trim().split('\n').slice(1)){
   let a=row.split(',');let obj=cx.solve(a[2],a[3]);assert.equal(obj.N,+a[6]);assert.equal(obj.masks.size,+a[7]);assert.equal(obj.must,+a[8]);assert.equal(obj.may,+a[9]);assert.equal(obj.needs.size,+a[18]);
   let h={};for(const r of obj.results)h[r.B]=(h[r.B]||0)+1;assert.equal(Object.entries(h).map(e=>e.join(':')).join(';'),a[10]);ct++
 }
 console.log('n='+n+' all class representatives passed',ct)
}
