'use strict';
function simulate(pair,sign,clamp=-1,kick=-1,force=-1) {
 const J=c=>[0,2,1,3][c], rev=arr=>sign<0?arr.map(J):arr.slice();
 let arr=rev(Array.from('0u0000000002v201202000000'.replace('u',pair[0]).replace('v',pair[1]),Number));
 const movie=[],ops=[];
 for(let t=0;t<=16;++t){
  if(t===6&&clamp>=0)arr[2]=clamp;
  movie.push(arr.slice());
  if(t===8&&kick>=0)arr[1]=kick;
  const a=rev(arr),b=[];
  for (let i=0;i<25;i++){
   const get=(x,y)=>a[((Math.floor(i/5)+y+5)%5)*5+(i%5+x+5)%5]>>1;
   let s=get(-1,0)+get(0,-1)+get(1,0)+get(0,1);
   let f=Number(s>0&&s<=2&&!get(1,1)&&!get(1,-1)&&!get(-1,1)&&!get(-1,-1));
   if(i===1){if(t===7&&force>=0)f=force;ops.push(f);}
   b.push((a[i]>>1)+2*((a[i]&1)^f));
  }
  arr=rev(b);
 }
 return {movie,ops};
}
if(typeof module!='undefined')module.exports=simulate;
if(typeof document!='undefined'){
 const el=id=>document.getElementById(id), num=id=>Number(el(id).value);
 function update(){
  const t=num("t"),s=num("sign"),pair=el('pair').value, c=num("clamp"),k=num("kick");
  const run=simulate(pair,s,c,k,num("force")),a=run.movie[t],original=simulate(pair,s);
  const show=a.slice();
  if(t===8&&k>=0)show[1]=k;
  let cells='';
  for(let i=0;i<25;i++){
   const label=({1:"R",2:"M",12:"Q"})[i]||"";
   const fill=["#f1f4f6","#245a88","#904619","#332545"][show[i]],txt=show[i]===0?"#526677":"white";
   cells+='<g transform="translate('+(6+i%5*57)+' '+(6+Math.floor(i/5)*57)+')"><rect x="1" y="1" width="52" height="52" rx="7" fill="'+fill+'" stroke="'+(label?'#0d263e':'none')+'" stroke-width="2"/><text x="27" y="34" font-size="21" font-weight="600" fill="'+txt+'">'+show[i]+'</text><text x="11" y="15" font-size="11" font-weight="700" fill="'+txt+'">'+label+'</text></g>';
  }
  el('field').innerHTML=cells;
  el('stamp').textContent='Шаг '+(s*t)+(t===8&&k>=0?' · после замены R':'');
  el('result').textContent='В начале R = '+run.movie[0][1]+', Q = '+run.movie[0][12]+'. На шаге 6 M = '+run.movie[6][2]+'. Операция 7 → 8 в R равна '+run.ops[7]+'.';
  el('decision').textContent='R на шаге 8 до повторного сбоя = '+run.movie[8][1]+' (без вмешательств '+original.movie[8][1]+'). На шаге 16 R = '+run.movie[16][1]+'.';
  el('prev').disabled=t===0;el('next').disabled=t===16;
 }
 for(const n of ['pair','sign','clamp','kick','force','t'])el(n).oninput=update;
 for(const [id,d] of [['prev',-1],['next',1]])el(id).onclick=()=>{el("t").value=num("t")+d;update()};
 el('reset').onclick=()=>{for(const i of ['kick','force','clamp'])el(i).value=-1;el('t').value=8;update()};
 update();el("lab").hidden=false;
}
