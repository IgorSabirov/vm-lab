const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('ReturnLoop_906.html','utf8');
const ids={},document={getElementById:id=>ids[id]},choices={};
for (const e of html.matchAll(/ id="([^"]+)"/g)){assert(!ids[e[1]]);ids[e[1]]={addEventListener(x,f){this[x]=f}}}
for(const h of html.matchAll(/href="#([^"]+)"/g))assert(ids[h[1]]);
for (const e of html.matchAll(/<select id="([^"]+)">([\s\S]+?)<\/select>/g)){
 choices[e[1]]=[...e[2].matchAll(/value="([^"]+)"/g)].map(v=>v[1]);
 ids[e[1]].value=e[2].match(/value="([^"]+)" selected/)[1];
}
ids.tick.value=2;vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
assert(ids.stats.innerHTML.includes('2222') && ids.read.innerHTML.includes('0,918 / 1,585'));
ids.back.click();assert(ids.stats.innerHTML.includes('2233'));ids.next.click();
assert(ids.compare.textContent.includes('9/4') && ids.compare.textContent.includes('κ = 6 '));
let k=0;
for(const w of choices.seed)for(const s of choices.sign)for(let t=0;t<=91;t++){
 ids.seed.value=w;ids.sign.value=s;ids.tick.value=t;ids.tick.input();k++;
 assert(!/undefined|NaN/.test(ids.plot.innerHTML+ids.read.innerHTML+ids.stats.innerHTML));
}
for(const w of choices.arrangement){ids.arrangement.value=w;ids.arrangement.change();assert(!/undefined|NaN/.test(ids.compare.textContent))}
assert(k===2760&&choices.arrangement.length===36);
console.log(k,'step views and 36 colour permutations checked');
