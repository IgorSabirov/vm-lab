const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('ColourClock_906.html','utf8');
const nodes={},document={getElementById:id=>nodes[id]},choices={};
for (const e of html.matchAll(/ id="([^"]+)"/g)){assert(!nodes[e[1]]);nodes[e[1]]={addEventListener(x,f){this[x]=f}}}
for(const h of html.matchAll(/href="#([^"]+)"/g))assert(nodes[h[1]]);
for (const e of html.matchAll(/<select id="([^"]+)">([\s\S]+?)<\/select>/g)){
 choices[e[1]]=[...e[2].matchAll(/value="([^"]+)"/g)].map(v=>v[1]);
 nodes[e[1]].value=e[2].match(/value="([^"]+)" selected/)[1];
}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
assert(nodes.summary.innerHTML.includes('1 из 729'));
assert(nodes.answer.innerHTML.includes('1 из 36'));
let z=0;
for(let w of choices.one)for(let n of choices.scope)for(let i of choices.neg)for(let j of choices.pos)for(let d of choices.diff){
 for(let [name,v] of Object.entries({one:w,scope:n,neg:i,pos:j,diff:d}))nodes[name].value=v;
 const a=nodes.diff.change();
 assert(a.includes(w));assert(!/undefined|NaN/.test(nodes.chart.innerHTML+nodes.summary.innerHTML));
 if(w==='B7C'&&n==='729'&&i==='2'&&j==='2')assert(a.length===[1,8,99][+d]);
 z++;
}
console.log('single',z);z=0;
for (let r of choices.read)for(let s of choices.sign)for(let h of ['1','2','3','4','8','12']){
 let count=0,G=new Set();
 for(let w of choices.seed){
    for(let [name,v] of Object.entries({seed:w,read:r,sign:s,h:h}))nodes[name].value=v;
    let a=nodes.read.change();assert(a.includes(w));G.add(a.join(' '));count+=a.length===1;
    assert(!/undefined|NaN/.test(nodes.signals.innerHTML+nodes.answer.innerHTML));z++;
 }
 if(s==='pm'&&+h>=4){
    const e={g:[36,36],E:[31,30],ET:[34,33],T:[34,33],O:[9,0],M:[8,0],N:[9,0],EO:[32,30]};
    if(e[r])assert.deepStrictEqual([G.size,count],e[r]);
 }
}
console.log('panel',z);
