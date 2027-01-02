'use strict';
// Same preparation class as transfer, with the original 2,2 included.
// Can a simultaneous upper bit distinguish C+ from D+ when Z=1?
const {step,light,hex,letters,decode}=require('./engine.js');
const fs=require('node:fs'),path=process.argv[2]||'data';
let w=letters('101112'),rows=[],counts={},a=new Map(),evidence={};
for(let left=0;left<16;left++)if(left&10)for(let right of [2,11,14,15]){
 for(let c of [12,13])for(let s of [1,-1]){
   const tag=(c===12?'C':'D')+(s>0?'p':'m');
   for(let j=0;j<4096;j++){
    const g=[left,c,right,j>>8,(j>>4)&15,j&15];
    let z=[g,w],res=null;
    for(let t=1;t<=8;t++){
       z=step(z,s);
       if(light(z[1])){
         for(let m=0;m<z[1].length;m++){let r=decode(z[1],m);if(r)res=r}
         break;
       }
    }
    if(!res||s!==res.s)throw Error('missing');
    if(s===1&&res.split===1){
      let n=z[0].length;
      let v=Array.from({length:11},(_,m)=>z[0][(res.i+m-5+n)%n]);
      const key=hex(v);
      if(!a.has(key))a.set(key,[0,0]);a.get(key)[c-12]++;
      for(let d=-5;d<=5;d++){
         let k=d+':'+tag;
         if(!counts[k])counts[k]=Array(16).fill(0);
         counts[k][v[d+5]]++;
      }
    }else if(res.letter!==tag[0])throw Error('unexpected error');
   }
 }
}
// Build a small lossless decision tree on the enumerated domain.
// 6 predicates per site: two port-presence masks and four individual bits.
const masks=[5,10,1,2,4,8];
let sample=[];
for(let [v,q] of a){
  if(q[0]&&q[1])throw Error('conflicting pattern');
  let u=letters(v.slice(2,9));let x=new Uint8Array(42);
  for(let i=0;i<42;i++)x[i]=+(!!(u[Math.floor(i/6)]&masks[i%6]));
  sample.push({x,y:+!!q[1]});
}
let leaves=0,depth=0,occ=new Map();
for(let {x,y} of sample){
 const k=Array.from(x).filter((_,j)=>j%6<2).join('');
 if(!occ.has(k))occ.set(k,[0,0]);occ.get(k)[y]++;
}
const occupancy=[occ.size,Array.from(occ.values()).filter(([a,b])=>a&&b).length];
function fit(S,d){
 let n=S.length,m=0,pos=new Int32Array(42),cnt=new Int32Array(42);
 for(let {x,y} of S){
  m+=y;
  for(let j=0;j<42;j++){cnt[j]+=x[j];pos[j]+=x[j]*y}
 }
 if(m===0||m===n){leaves++;depth=Math.max(depth,d);return +(m>0)}
 let best=-1,k=-1;
 for(let j=0;j<42;j++){
  const t=cnt[j];if(!t||t===n)continue;
  const gain=(n*pos[j]-t*m)**2/(t*(n-t));
  if(gain>best){best=gain;k=j}
 }
 if(k<0)throw Error('non-separable');
 return [k,fit(S.filter(r=>!r.x[k]),d+1),fit(S.filter(r=>r.x[k]),d+1)];
}
let tree=fit(sample,0);
for(let {x,y} of sample){
 let p=tree;while(Array.isArray(p))p=p[1+x[p[0]]];if(p!==y)throw Error('wrong leaf')
}
fs.writeFileSync(path+'/tree.js','const readTree='+JSON.stringify(tree)+';\n');
console.log({leaves,depth,occupancy});
let sets=[];
for(let radius=0;radius<=5;radius++){
 let tab=new Map();
 for(let [v,b] of a){
  let k=v.substring(5-radius,6+radius);
  if(!tab.has(k))tab.set(k,[0,0]);
  let q=tab.get(k);q[0]+=b[0];q[1]+=b[1]
 }
 let mixed=0,errors=0;
 for(let [k,q] of tab)if(q[0]&&q[1]){mixed++;errors+=Math.min(...q)}
 sets.push([radius,tab.size,mixed,errors])
}
fs.writeFileSync(path+'/resolve.json',JSON.stringify({sets,counts,occupancy,leaves,depth},null,2)+'\n');
console.log(sets);
for(let d=-5;d<=5;d++)console.log(d,...['Cp','Dp'].map(tag=>counts[d+':'+tag].map((x,i)=>x?hex([i]):'').join('')));
