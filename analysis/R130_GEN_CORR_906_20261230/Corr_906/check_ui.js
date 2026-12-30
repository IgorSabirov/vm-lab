const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('Corr_906.html','utf8');
const nodes=Object.fromEntries([...html.matchAll(/ id="([^"]+)"/g)].map(m=>[m[1],{addEventListener(type,fn){this[type]=fn}}]));
for (let n=1;n<=8;n++)assert(nodes['h'+n]);
nodes.word.value='246';nodes.delay.value=5;
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document:{getElementById:id=>nodes[id]}});
assert(nodes.read.innerHTML.includes('−0,001935221') && nodes.read.innerHTML.includes('>0,001935221'))
assert(nodes.read.innerHTML.includes('0,03997719'))
for(const key of ['125','136','246','147','357'])for(let n=0;n<12;n++){
 nodes.word.value=key;nodes.delay.value=n;nodes.word.input();nodes.delay.input()
 assert(!/NaN|undefined/.test(nodes.plot.innerHTML+nodes.read.innerHTML))
 assert.equal((nodes.read.innerHTML.match(/<b class/g)||[]).length,6)
 assert.equal((nodes.plot.innerHTML.match(/polyline/g)||[]).length,2)
}
console.log('60 readout settings OK, 8 sections, reference signs checked')
