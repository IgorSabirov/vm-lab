'use strict';
// External checks for the first pulse only. Run in the generated directory.
const fs=require('node:fs'), assert=require('node:assert/strict');
const {step,light,hex,letters,decode}=require('./engine.js');
const extended=require('./extended.js');
const read=file=>fs.readFileSync(file,'utf8').trim();
const rows=file=>read(file).split('\n').slice(1).map(s=>s.split(','));
const tree=JSON.parse(read('tree.js').split('=')[1].slice(0,-1));

function first(g,w,s) {
  let z=[letters(g),letters(w)],command=0;
  for(let t=1;t<=12;t++){
    const log={I:[],D:[]};
    z=step(z,s,false,false,log);
    if(t===1)for(let k=1;k<=2;k++)
      if(log.I.includes(['','S₁','S₂'][k]+'@'+(s===1?1:2)))command=k;
    if(!light(z[1]))continue;
    const hits=z[1].map((_,i)=>decode(z[1],i)).filter(Boolean);
    assert.equal(hits.length,1);
    const r=hits[0];
    assert.equal(r.s,s);
    return {t,s,command,read:r.split,lower:hex(z[1]),raw:r.letter,
            upper:hex(z[0]),corrected:extended(z[0],r,tree)};
  }
  assert.fail('No impulse for '+g+'/'+w+' s='+s);
}

const shape=JSON.parse(read('shape.json'));
assert.deepEqual([shape.ctrl,shape.erased,shape.nonunique,shape.wrongCommand,shape.miss],
                 [2097152,2097152,0,0,0]);
const bySign={p:0,m:0};
for(const [key,n] of Object.entries(JSON.parse(read('joint_counts.json')).freq))bySign[key[1]]+=n;
assert.deepEqual(bySign,{p:1048576,m:1048576});
const transfer=rows('transfer.csv');
assert.equal(transfer.length,47*4);
for(const [l,r,tag,n,miss,many,sign,split,letter,errors] of transfer){
  const k='ABEF'.includes(l)&&tag==='Dp'?4096:0;
  assert.deepEqual([+n,+miss,+many,+sign,+split,+letter,+errors],[4096,0,0,0,k,k,k]);
}

const summary=['s,command,off,on'];
for(const direction of [1,-1]){
  const bins=[[0,0],[0,0],[0,0]];
  for(const [s,k,alt,t,sign,y,n,g,lower] of rows('broad.csv')){
    if(+s!==direction)continue;
    const r=first(g,'101112',+s);
    assert.deepEqual([r.command,r.t,r.s,r.read,r.lower],[+k,+t,+sign,+y,lower]);
    if(+s<0)assert.equal(+y,Number(+t>4));
    bins[+k][+y]+=Number(n);
  }
  assert.equal(bins.flat().reduce((a,b)=>a+b),16**6);
  bins.forEach((v,k)=>summary.push([direction,['none','S1','S2'][k],...v].join(',')));
}
fs.writeFileSync('broad_summary.csv',summary.join('\n')+'\n');
const sample=rows('sample.csv');
assert.equal(sample.length,4096);
for(const [s,g,t,sign,y,lower] of sample){
  const r=first(g,'101112',+s);
  assert.deepEqual([r.t,r.s,r.read,r.lower],[+t,+sign,+y,lower]);
}

const cases=[];
for(const [g,w] of [['2C2000','101112'],['AD2000','101112'],['AC2AB5','505952'],['AD2F13','101912']]){
  const r=first(g,w,1);
  cases.push({g,w,...r});
  if(w==='101112'){
    assert.deepEqual([r.t,r.lower,r.read,r.raw,r.corrected],[5,'9010013',1,'C',g[1]]);
    assert.equal(r.command,g[1]==='C'?2:0);
  }else assert.notEqual(r.corrected,g[1]);
}
fs.writeFileSync('examples.json',JSON.stringify(cases,null,2)+'\n');
console.log('First pulse by sign',bySign,'C++ vs JS',sample.length,'cases',cases);
