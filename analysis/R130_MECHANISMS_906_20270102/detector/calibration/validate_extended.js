'use strict';
const fs=require('node:fs'),path=process.argv[2]||'.';
const {step,light,hex,makeLower,decode}=require('./engine.js'),extended=require('./extended.js');
const tree=JSON.parse(fs.readFileSync(path+'/tree.js','utf-8').trim().split('=')[1].slice(0,-1));
let out=['group,tag,N,missing,wrong_direction,wrong_raw,wrong_extended,example'];
for(let test of [0,1])for(let c of [12,13])for(let s of [1,-1]){
 let n=0,miss=0,wrong=0,raw=0,sign=0,ex='';
 for(let left=0;left<16;left++)if(left&10)for(let right of [2,11,14,15]){
  for(let i=test?1:0;i<=(test?127:0);i++){
   const w=makeLower(i);
   for(let q=0;q<(test?16:4096);q++){
    const j=test?(i*113+q*277+524*left+37*right+906)&4095:q;
    const g=[left,c,right,j>>8,(j>>4)&15,j&15];
    let z=[g,w],res=null;
    for(let t=1;t<=8;t++){
     z=step(z,s);
     if(light(z[1])){
      for(let m=0;m<z[1].length;m++){let y=decode(z[1],m);if(y){if(res)throw Error('multiple');res=y}}
      break;
     }
    }
    n++;
    if(!res){miss++;continue}
    if(res.s!==s)sign++;
    if(res.letter!==hex([c]))raw++;
    if(extended(z[0],res,tree)!==hex([c])){wrong++;if(!ex)ex=hex(g)+'/'+hex(w)}
   }
  }
 }
 if(!test&&(miss||sign||wrong))throw Error('reference class');
 out.push([test?'new_lower_sample':'reference',hex([c])+(s>0?'p':'m'),n,miss,sign,raw,wrong,ex].join(','));
}
console.log(out);fs.writeFileSync(path+'/extended.csv',out.join('\n')+'\n');
