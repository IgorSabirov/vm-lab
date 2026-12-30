const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('SelfClock_906.html','utf8');
const nodes={},document={getElementById:id=>nodes[id]},choices={};
for (const e of html.matchAll(/ id="([^"]+)"/g)){assert(!nodes[e[1]]);nodes[e[1]]={addEventListener(x,f){this[x]=f}}}
for(const h of html.matchAll(/href="#([^"]+)"/g))assert(nodes[h[1]]);
for (const e of html.matchAll(/<select id="([^"]+)">([\s\S]+?)<\/select>/g)){
 choices[e[1]]=[...e[2].matchAll(/value="([^"]+)"/g)].map(v=>v[1]);
 nodes[e[1]].value=e[2].match(/value="([^"]+)" selected/)[1];
}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
assert(nodes.out2.innerHTML.includes('1 из 729'));assert(nodes.out.innerHTML.includes('2 из 16'));
let n=0;
for(const w of choices.word)for(const r of choices.ray)for(const k of choices.depth)for(const d of choices.metric){
    for(let [i,v] of Object.entries({word:w,ray:r,depth:k,metric:d}))nodes[i].value=v;
    let a=nodes.ray.change();assert(a.includes(w));
    if(r==='-1')assert(a.length===16);
    if(r==='1'&&+k>=5)assert(a.length===1);
    assert(!/NaN|undefined/.test(nodes.out.innerHTML));n++
}
console.log('fixed pair',n);n=0;
for(const w of choices.target)for(const r of choices.side)for(const k of choices.window)for(const p of choices.which){
    for(let [i,v] of Object.entries({target:w,side:r,window:k,which:p}))nodes[i].value=v;
    let a=nodes.which.change();assert(a.includes(w));
    if(w==='6BD'||w==='E79'){
        if(r==='b'&&p==='01'&&+k===8)assert(a.length===1);
        if(p.length===1)assert(a.length>1);
        if(p==='1')assert(a.includes(w==='6BD'?'79E':'BD6'));
    }
    assert(!/NaN|undefined/.test(nodes.out2.innerHTML));n++
}
console.log('mirror',n)
