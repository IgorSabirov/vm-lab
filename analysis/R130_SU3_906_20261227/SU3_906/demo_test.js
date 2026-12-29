// Run the self-contained viewer under Node with an inert DOM and canvas.
const fs=require('fs'),vm=require('vm'),assert=require('node:assert/strict');
const code=fs.readFileSync('SU3_906.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={}, ctx={fillRect(){},strokeRect(){},fillText(){}};
const item=()=>({value:1,children:[],dataset:{},getContext(){return ctx},setAttribute(){},replaceChildren(){this.children=[]},appendChild(b){this.children.push(b)}});
const document={getElementById(id){return dom[id]??=item()},createElement:item};
const run=vm.createContext({document,clearInterval,assert,console});
vm.runInContext(code,run);
const ev=s=>vm.runInContext(s,run);
const rows=fs.readFileSync('v/full_trajectory.csv','utf8').trim().split(/\r?\n/).slice(1).map(l=>l.split(','));
for (const law of [1,2]) for(const direction of [1,-1]){
 dom.mode.value=law; dom.dir.value=direction;ev('init()');
 assert.equal(ev('info(P).word'),'0321');
 assert.equal(ev('between(P+offset,stop)'),'0132');
 assert.equal(ev('info(2*P).word'),'0123');
 assert.equal(ev("info(offset).phase"),'B');
 assert.equal(ev("info(P).phase"),'A');
 ev('for(let j=start;j<=stop;j++){go(j);for(let k=0;k<4;k++){const r=step(frames[j][k],-d);if(j>start)assert(r.every((x,i)=>x===frames[j-1][k][i]))}}');
 if (law===2){
   for(const [letter,s,t,word,dist] of rows)if(letter==='A'&&+s===direction){
    assert.equal(ev('info('+t+').word'),word);
    assert.equal(ev('info('+t+').distinct'),+dist);
   }
 }
 if(law===1&&direction===1){
   assert.equal(ev('frames[-2][3][site]'),0);
   assert.equal(ev('frames[-2][3].includes(3)'),false);
   assert.equal(ev('[0,3,28,31,56,59].map(j=>info(j).word).join(" ")'),'0123 0213 0321 0312 0123 0213');
 }
 dom.zoom.onclick();dom.zoom.onclick();
 console.log(law,direction,ev("offset"),dom.traj.textContent);
}
