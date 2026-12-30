const fs=require('fs'),vm=require('vm'),assert=require('assert'),html=fs.readFileSync('Identity_906.html','utf8');
const nodes={},document={getElementById:id=>nodes[id]};
for(const e of html.matchAll(/ id="([^"]+)"/g)){assert(!nodes[e[1]]);nodes[e[1]]={addEventListener(x,f){this[x]=f}}}
for(const e of html.matchAll(/href="#([^"]+)"/g))assert(nodes[e[1]]);
for(const h of html.matchAll(/<select id="([^"]+)">([\s\S]+?)<\/select>/g))nodes[h[1]].value=h[2].match(/value="([^"]+)" selected/)[1];
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
let n=0;
for(let row of fs.readFileSync('four/results.csv','utf8').trim().split('\n').slice(1)){
 let [c,s,r,status,j]=row.split(',');
 if(r==='Y2')continue;
 nodes.case.value=c;nodes.sign.value=s;nodes.pair.value=r==='D'?'off':r.slice(1);
 const first=nodes.pair.change();
 assert((j===''?-1:Number(j))===first);
 assert(!/undefined|NaN/.test(nodes.answer.innerHTML));n++;
}
assert(n===68);console.log(n,'panel checks');
