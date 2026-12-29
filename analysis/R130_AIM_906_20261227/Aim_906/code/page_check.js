const fs=require('fs'),vm=require('vm'),assert=require('assert');
const s=fs.readFileSync('Aim_906.html','utf8'),all={};
for(let m of s.matchAll(/ id="([^"]+)"/g)){assert(!all[m[1]],m[1]);all[m[1]]={hidden:true}}
for(let [k,v] of Object.entries({pair:'21',sign:'1',t:8,clamp:'-1',kick:'-1',force:'-1'}))all[k].value=v;
const doc={getElementById(id){assert(all[id]);return all[id]}};
vm.runInNewContext(s.split('<script>')[1].split('</script>')[0],{document:doc});
assert(!all.lab.hidden && !s.includes('class="math display"')&&!s.includes('class="math inline"'));
let n=0;
for(let sign of ['1','-1'])for(let pair of ['11','12','21','22'])for(let c=-1;c<=3;c++)for(let k=-1;k<=3;k++)for(let f=-1;f<2;f++) {
 Object.assign(all.sign,{value:sign});all.pair.value=pair;all.clamp.value=c;all.kick.value=k;all.force.value=f;
 all.sign.oninput();assert.equal((all.field.innerHTML.match(/<rect /g)||[]).length,25);
 assert(!/undefined|NaN/.test(all.decision.textContent));all.next.onclick();all.prev.onclick();assert.equal(all.t.value,8);n++;
}
all.reset.onclick();assert.equal(all.clamp.value,-1);console.log('PASS built HTML, simulated DOM events for '+n+' settings');
