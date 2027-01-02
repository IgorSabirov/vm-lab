'use strict';
// Ring coordinates are taken modulo each current length. Labels never enter step().
const hex=a=>a.map(x=>x.toString(16).toUpperCase()).join('');
const letters=s=>Array.from(s,c=>parseInt(c,16));
const shift=(x,s)=>x.map((a,i)=>(a&10)|(x[(i+s+x.length)%x.length]&5));
const paint=(x,s)=>x.map(a=>((a>>2)|((a&3)<<2))^((a&5)&&(a&10)?a&(s>0?12:3):0));
const rho=[0,9,1,3,4,13,2,7,8,6,5,11,12,14,10,15],inv=rho.map((_,i)=>rho.indexOf(i));
const K=x=>(x&3)===3;
function impact(w,s,skip,log){
 const n=w.length;
 return w.map((x,i)=>{
  let e=(K(w[(i+n-1)%n])-K(w[(i+1)%n]))*s;
  let y=skip||!e?x:(e>0?rho:inv)[x];
  if(log&&y!==x)log.D.push(hex([x])+'→'+hex([y]));
  return y;
 });
}
function geometry(g,w,skip,log){
 let G=[],W=[],n=g.length;
 const unit=i=>w[i]?-1:g[i];
 const pair=(a,b)=>a===1&&b===2?3:a===8&&b===4?12:0;
 if(skip)return [g,w];
 for(let i=0;i<n;i++){
  let a=unit(i),b=unit((i+1)%n),c=unit((i+n-1)%n);
  if(a===3||a===12){G.push(...(a===3?[1,2]:[8,4]));W.push(0,0);if(log)log.I.push((a===3?'S₁':'S₂')+'@'+i)}
  else if(pair(a,b)){G.push(pair(a,b));W.push(0);if(log)log.I.push((a===1?'J₁':'J₂')+'@'+i)}
  else if(!pair(c,a)){G.push(g[i]);W.push(w[i])}
 }
 return [G,W]
}
function step([g,w],s,noI=false,noD=false,log=null){
 if(s>0){
  let [G,W]=geometry(g,impact(w,1,noD,log),noI,log);
  return [paint(shift(G,1),1),shift(W,1)]
 }
 let [G,W]=geometry(shift(paint(g,-1),-1),shift(w,-1),noI,log);
 return [G,impact(W,-1,noD,log)]
}
function light(w){
 let code=0;
 for(let i=0;i<w.length;i++)if(K(w[i])){
  const x=w[(i+1)%w.length];
  if(x===9||x===13)code|=1;
  if(x===6||x===14)code|=2;
 }
 return code;
}
function makeLower(i){
 return [1+4*(i&1),0,1+4*((i>>1)&1),1+4*((i>>2)&3),1+4*((i>>4)&1),2+4*((i>>5)&3)];
}
function series(g,w,s,n=7,skipI=false,skipD=0){
 let z=[letters(g),letters(w)],rows=[];
 for(let t=0;t<=n;t++){
  let q={I:[],D:[]};
  if(t>0)z=step(z,s,skipI&&t===1,t===skipD,q);
  rows.push({...q,t:t*s,g:hex(z[0]),w:hex(z[1]),light:light(z[1])});
 }
 return rows;
}
// Called only on the first frame with light. No time, sign or upper word in the input.
function decode(w,i){
 const n=w.length,at=k=>w[(i+k+n*3)%n];
 if(!K(at(0))||![9,13,6,14].includes(at(1)))return null;
 const s=at(1)&1?1:-1,offset=-3*s,bit=at(offset)&1;
 return {s,offset,bit,split:1-bit,letter:((s>0)===(!bit))?'C':'D',i,readAt:(i+offset+3*n)%n}
}
if(typeof module!=='undefined')module.exports={step,light,hex,letters,makeLower,series,K,decode};
