// Optional numerical check of the embedded HTML controls, without a browser.
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const f=fs.readFileSync(__dirname+'/../Vlasov_ADD.html','utf8'), parts=[...f.matchAll(/ id="([^"]+)"/g)].map(m=>m[1]);
const nodes=Object.fromEntries(parts.map(id=>[id,{value:'',add(opt){if(opt.active)this.value=opt.value}}]));
nodes.mode.value='circle';
const sandbox={document:{getElementById(id){assert(nodes[id]);return nodes[id]}},Option:class{constructor(label,value,d,s){this.value=value;this.active=s}}};
vm.createContext(sandbox);
vm.runInContext(f.match(/<script>([\s\S]*?)<\/script>/)[1],sandbox);
const api=s=>vm.runInContext(s,sandbox);
for(let t=0;t<=24;t++){
 api('bridge('+t+')');
 assert(nodes.estat.textContent.startsWith('Совпадают'));
 assert.equal((nodes.erows.innerHTML.match(/ focus/g)||[]).length,24);
 const d=api('data['+t+']');
 for(const [row,profile] of [[d.vrow0,d.A],[d.vrow3,d.B]]){
  for(let i=0;i<12;i++)assert.equal(row[(2*i+t)%24]==='1',profile[i]==='1');
 }
}
for(let t=0;t<=4;t++){
 api('ring('+t+')');assert.equal(nodes.a.value,t);
}
for(let L=6;L<=16;L++){
 nodes.length.value=L;nodes.ret.onclick();
 assert.equal(nodes.b.value,L-3);assert(nodes.readout.textContent.includes('B = 2'));
 for(let t=-4;t<=L+1;t++){
  api('show('+t+')');
  const vals=nodes.readout.textContent.match(/A = (\d).*B = (\d)/);
  const i=(2*L-t)%L;
  assert.equal(vals[1],'132'[i]||'0');assert.equal(vals[2],'1332'[i]||'0');
 }
}
nodes.mode.value='line';nodes.mode.onchange();nodes.past.onclick();assert(nodes.readout.textContent.includes('B = 3'));
for(let t=1;t<=16;t++){api('show('+t+')');assert(nodes.readout.textContent.includes('A = 0  /  B = 0'))}
console.log('PASS: JavaScript data, controls and detector values with a minimal DOM stub. No browser rendering.');
