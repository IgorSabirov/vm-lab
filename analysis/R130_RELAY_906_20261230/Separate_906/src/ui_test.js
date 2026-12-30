const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('Separate_906.html','utf8');
const nodes={},document={getElementById:id=>nodes[id]},choices={};
for (const e of html.matchAll(/ id="([^"]+)"/g)){assert(!nodes[e[1]]);nodes[e[1]]={addEventListener(x,f){this[x]=f}}}
for(const h of html.matchAll(/href="#([^"]+)"/g))assert(nodes[h[1]]);
for (const e of html.matchAll(/<select id="([^"]+)">([\s\S]+?)<\/select>/g)){
 choices[e[1]]=[...e[2].matchAll(/value="([^"]+)"/g)].map(v=>v[1]);
 nodes[e[1]].value=e[2].match(/value="([^"]+)" selected/)[1];
}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
assert(nodes.answer.innerHTML.includes('28 из 36') && nodes.answer.innerHTML.includes('312'));
let n=0;
for(let word of choices.word)for(let sign of choices.sign)for(let depth of choices.depth)for(let method of choices.method){
 for(const [k,v] of Object.entries({word,sign,depth,method}))nodes[k].value=v;
 const q=nodes.method.change();assert(q.includes(word));n++;
 assert(!/undefined|NaN/.test(nodes.answer.innerHTML));
 if(word==='6BD'&&depth==='3'&&sign==='both'){
  if(method==='PME')assert(q.length===1);
  if(method==='PM')assert(q.includes('79E'));
  if(method==='ME')assert(q.includes('FC3'));
  if(method==='PE')assert(q.includes('E79'));
 }
}
console.log(n,'views passed');
