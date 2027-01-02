'use strict';
const fs=require('node:fs'),{step,light,hex,letters,makeLower,decode}=require('./engine.js');
const OUT=process.argv[2]||'data';
let rows=['w,N,wrong4,wrong5_A,wrong5_type,wrong_tau,wrong_tau_code,wrong_full5,first_failure'];
let shape={},counter={},miss=0,oldTimingErrors=0,oldSpatialErrors=0,erased=0,ctrl=0,wrongCommand=0,second=0,third=0,change={},nonunique=0;
let total=[0,0,0,0,0,0,0],freq={},traces={};
for(let i=0;i<128;i++){
 let w=makeLower(i),r=total.map(()=>0),fail='';
 for(let j=0;j<4096;j++){
  const suffix=[j>>8,(j>>4)&15,j&15];
  for(let c of [12,13])for(let s of [1,-1]){
   const g=[2,c,2,...suffix],tag=(c===12?'C':'D')+(s>0?'p':'m');
   let z=[g,w],tau=0,a=0,b=0,h=0,pat=0;
   const old=tag==='Dm'&&[2,11,14,15].includes(suffix[0]);
   const extra=old&&!(w[3]&8);
   const delay=(c===12)===(s>0),expected=4+Number(delay)+2*extra;
   for(let t=1;t<=Math.max(5,expected);t++){
     const prev=z,log=t===1||t===expected||(extra&&t<=3)?{D:[],I:[]}:null;
     z=step(z,s,false,false,log);let v=light(z[1]);
     if(t===1&&log.I.includes(s>0?'S₂@1':'S₂@2')!==delay)wrongCommand++;
     if(extra&&t===2&&log.I.includes('S₁@4'))second++;
     if(extra&&t===3&&log.I.includes('S₂@5'))third++;
     if(!tau&&v){
       tau=t;h=v;
       let W=z[1],N=W.length,id=-1;
       for(let m=0;m<N;m++)if((W[m]&3)===3&&[9,13,6,14].includes(W[(m+1)%N])){
          if(id>=0)throw Error('multiple');
          id=m;
       }
       const u=(k)=>W[(id+k+N*2)%N]&3;
       const low=Array.from({length:N},(_,k)=>u(k)).join('');
       const key=tag+'_'+tau+'_'+low;
       shape[key]=(shape[key]||0)+1;
       const st=tag+'_'+[-4,-3,-2,-1,0,1,2,3,4].map(u).join('');
       counter[st]=(counter[st]||0)+1;
       if((c===12)!==(h===1?u(-3)===0:u(-4)===2))oldSpatialErrors++;
       if(tau!==4+Number(delay)+2*old)oldTimingErrors++;
       let read=decode(W,id);
       if(read.s!==s||read.letter!==tag[0]||read.split!==Number(delay))miss++;
       if(log){
          const k=log.D.join(' ');
          change[k]=(change[k]||0)+1;
          if(log.D.length!==1)nonunique++;
       }
       if(!light(step(prev,s,false,true)[1]))erased++;
       ctrl++;
     }
     if(t<=5)pat=pat*4+v;
     if(t===4)a=v;if(t===5)b=v;
   }
   const flags=[1,!!a===delay,!!(b&1)!==(c===12),b!==(extra?0:c===12?1:2),tau!==expected,h!==(s>0?1:2),pat!==({Cp:1,Cm:9,Dp:6,Dm:extra?0:2})[tag]];
   for(let k=0;k<flags.length;k++)r[k]+=Number(flags[k]);
   if(!fail&&flags.slice(1).some(Boolean))fail=hex(g)+'/'+s+'/'+pat;
   let key=tag+'_'+tau+'_'+a+'_'+b+'_'+h;
   freq[key]=(freq[key]||0)+1;
  }
 }
 rows.push([hex(w),...r,fail].join(','));
 r.forEach((v,k)=>total[k]+=v);
 if(i===0)console.log(rows[1]);
}
fs.writeFileSync(OUT+'/joint.csv',rows.join('\n')+'\n');
fs.writeFileSync(OUT+'/joint_counts.json',JSON.stringify({total,freq},null,2)+'\n');
fs.writeFileSync(OUT+'/shape.json',JSON.stringify({shape,counter,miss,wrongCommand,oldSpatialErrors,oldTimingErrors,erased,ctrl,nonunique,change,second,third},null,2)+'\n');
console.log(total,freq,{miss,wrongCommand,oldSpatialErrors,oldTimingErrors,erased,ctrl,nonunique,change,second,third});
if(total.slice(1).some(Boolean)||miss||wrongCommand||ctrl!==total[0])throw Error('failed local readout');
