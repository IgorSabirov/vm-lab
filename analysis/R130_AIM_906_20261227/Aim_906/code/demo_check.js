const fs=require('fs'),assert=require('assert/strict'),run=require('./demo');
const rows=fs.readFileSync('data/joint/closed_detail.csv','utf8').trim().split(/\r?\n/).slice(1).map(l=>l.split(',')).filter(r=>r[0]=='19');
assert.equal(rows.length,8);
for (const [,sig,u,v,r,m,n,f,a,cmd,out,,again] of rows) {
 const s=Number(sig),p=s>0?u+v:String(3-u)+String(3-v);
 const {movie,ops}=run(p,s);
 assert.equal(movie.length,17);assert(movie.every(row=>row.length===25));
 for(const [i,k] of [[1,r],[2,m]])assert.equal(movie.slice(0,9).map(e=>e[i]).join(''),k);
 assert.equal(ops[7],Number(f));
 for(let i=0;i<4;i++){
 const x=run(p,s,i);
 assert.equal(x.ops[7],Number(cmd[i]));
 assert.equal(x.movie[8][1],Number(out[i]));
 assert.equal(run(p,s,-1,i).movie[16][1],Number(again[i]));
 }
 for(let k=0;k<2;k++)assert.equal(run(p,s,-1,-1,k).movie[8][1],Number(a)^((Number(f)^k)*(s===1?2:1)));
}
console.log('Demo traces, commands, mediator interventions, forced actions and second perturbations verified for 8 input/direction combinations.');
