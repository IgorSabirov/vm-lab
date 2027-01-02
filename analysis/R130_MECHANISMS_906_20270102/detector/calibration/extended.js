'use strict';
// Assumes calibrated class of upper flanks and lower preparation, as documented.
function extended(g,r,tree){
 if(r.s<0||!r.split)return r.letter;
 let node=tree;
 while(Array.isArray(node)){
   const j=node[0],k=Math.floor(j/6)-3,mask=[5,10,1,2,4,8][j%6];
   node=node[1+Number(!!(g[(r.i+k+g.length*3)%g.length]&mask))];
 }
 return node?'D':'C';
}
if(typeof module!=='undefined')module.exports=extended;
