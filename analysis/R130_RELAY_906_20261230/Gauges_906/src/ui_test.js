const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('Gauges_906.html','utf8');
const nodes={},document={getElementById:id=>nodes[id]};
for(const e of html.matchAll(/ id="([^"]+)"/g)){assert(!nodes[e[1]]);nodes[e[1]]={options:[{}],addEventListener(x,f){this[x]=f}}}
for(const e of html.matchAll(/href="#([^"]+)"/g))assert(nodes[e[1]]);
for(const e of html.matchAll(/<select id="([^"]+)">([\s\S]+?)<\/select>/g))nodes[e[1]].value=e[2].match(/value="([^"]+)" selected/)[1];
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document});
assert(nodes.answer.innerHTML.includes('36 из 36'));
const methods={old:'MDE02',mix0:'DE02Y0',mix1:'DE02Y1',mix2:'DE02Y2',pure:'DE02E10',DE:'DE02',Z:'Z',Y:'Y',F:'F',T:'T'};
let n=0;
for(const key of ['36','729']){
 nodes.pool.value=key;nodes.pool.change();
 for(const [method,signal] of Object.entries(methods)){
  if(method==='old'&&key!=='36')continue;
  nodes.how.value=method;
  for(let line of fs.readFileSync('out/bridge.csv','utf8').trim().split('\n').slice(1)){
    const [size,q,h,c,u]=line.split(',');
    if(q!==signal||size!==key)continue;
    nodes.depth.value=h;
    const [matches,un,cl]=nodes.how.change();
    assert(matches.includes('7BC')&&un===Number(u)&&cl===Number(c));
    assert(!/NaN|undefined/.test(nodes.answer.innerHTML));n++;
  }
 }
}
nodes.pool.value='36';nodes.pool.change();nodes.depth.value='2';
for(const [method,count] of [['DY',28],['EY',15],['DE',2],['mix2',36]]){
 nodes.how.value=method;assert(nodes.how.change()[1]===count);n++;
}
for(const [sign,h] of [['+',12],['-',6]]){
 nodes.sign.value=sign;nodes.depth.value=h;assert(nodes.sign.change()[1]===36);n++;
}
console.log(n,'checks passed');
