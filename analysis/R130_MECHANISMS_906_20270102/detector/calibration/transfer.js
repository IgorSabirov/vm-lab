'use strict';
const fs=require('node:fs'),{step,light,hex,letters,decode}=require('./engine.js');
const OUT=process.argv[2]||'data';
let rows=['left,right,tag,N,absent,multiple,wrong_sign,wrong_split,wrong_letter,any_error,example'],tot=[0,0,0,0,0,0,0];
let w=letters('101112');
for(let left=0;left<16;left++)if(left&10)for(let right of [2,11,14,15]){
 if(left===2&&right===2)continue;
 for(let c of [12,13])for(let s of [1,-1]){
   const tag=(c===12?'C':'D')+(s>0?'p':'m');
   let f=tot.map(()=>0),fail='';
   for(let j=0;j<4096;j++){
    const g=[left,c,right,j>>8,(j>>4)&15,j&15];
    let z=[g,w],res=[],obs=false;
    for(let t=1;t<=7;t++){
       let log=t===1?{D:[],I:[]}:null;
       z=step(z,s,false,false,log);
       if(t===1)obs=log.I.includes(s>0?'S₂@1':'S₂@2');
       if(obs!==((c===12)===(s>0)))throw Error('wrong control');
       if(light(z[1])){
         for(let m=0;m<z[1].length;m++){let r=decode(z[1],m);if(r)res.push(r)}
         break;
       }
    }
    const r=res.length===1?res[0]:null;
    let flags=[1,res.length===0,res.length>1,!!r&&r.s!==s,!!r&&r.split!==Number(obs),!!r&&r.letter!==tag[0]];
    flags.push(flags.slice(1).some(Boolean));
    if(flags[6]&&!fail)fail=hex(g)+'/'+hex(z[1]);
    flags.forEach((v,k)=>f[k]+=Number(v));
   }
   f.forEach((v,k)=>tot[k]+=v);
   rows.push([hex([left]),hex([right]),tag,...f,fail].join(','));
 }
}
fs.writeFileSync(OUT+'/transfer.csv',rows.join('\n')+'\n');
console.log('transfer',tot);
