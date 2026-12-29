// Offline checks for the report's table selectors. Node.js, no dependencies.
const F=require('fs'),vm=require('vm'),assert=require('assert');
const doc=F.readFileSync('Compass_906.html','utf8');
const ids=Array.from(doc.matchAll(/\sid="([^"]+)"/g),m=>m[1]);
assert.equal(ids.length,new Set(ids).size);
for(const [,frag] of doc.matchAll(/href="#([^"]+)"/g))assert(ids.includes(frag));
assert(!doc.includes('<merror')&&!doc.includes('class="math inline"'));
for(const [,t] of doc.matchAll(/<table>([\s\S]*?)<\/table>/g)){
 const widths=Array.from(t.matchAll(/<tr[^>]*>([\s\S]*?)<\/tr>/g),m=>Array.from(m[1].matchAll(/<t[dh][ >]/g)).length);
 assert.equal(new Set(widths).size,1);
}
const els={};
for(const i of ids)els[i]={value:i==='nn'?'8':'',add(opt){if(!this.value)this.value=opt.value}};
const sandbox={document:{getElementById:s=>els[s]},Option:class{constructor(text,value){this.value=value}}};
vm.runInNewContext(doc.split('<script>')[1].split('</script>')[0],sandbox);
const t=F.readFileSync('horizon/horizons.csv','utf8').trim().split('\n').slice(1);
for(let i=1;i<=64;i++){
 els.nn.value=String(i);els.nn.oninput();
 assert.equal(els.tmax.textContent,i<=6?[2,4,4,8,7,12][i-1]:Number(t[i-1].split(',')[2]));
 assert(!els.freq.textContent.includes('NaN'));
}
for(let i=0;i<16;i++){
 els.first.value=(i>>2).toString(2).padStart(2,'0');els.second.value=(i%4).toString(2).padStart(2,'0');
 els.second.onchange();
 assert(!els.raw.textContent.includes('undefined'));
 for(const c of ['α','β','γ'])assert(els.raw.textContent.includes(c));
 assert(els.fix.textContent.includes(String(16+Number(i%4===0)+Number(i<4))));
}
console.log('Checked all 64 lengths, 16 outcome pairs, links, MathML parse markers and table widths.')
