const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync('Gen_906.html','utf8');
const nodes=Object.fromEntries([...html.matchAll(/ id="([^"]+)"/g)].map(m=>[m[1],{addEventListener(type,fn){this[type]=fn}}]));
for (let n=1;n<=8;n++)assert(nodes['h'+n]);
assert.equal((html.match(/class="mathbox"/g)||[]).length,18)
nodes.vis.value=100;nodes.state.value='min';nodes.eps.value=75;
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document:{getElementById:id=>nodes[id]}});
assert.equal(nodes.c4.textContent,'0,445335')
assert.equal(nodes.c7.textContent,'0,019643')
assert(nodes.bars.innerHTML.includes('0,02543615'))
nodes.state.value='min*';nodes.state.input();assert.equal(nodes.c7.textContent,'−0,019643');
for(const key of ['min','min*','max','mixed','triangle_1_-1'])for(let i=0;i<101;i++){
 nodes.state.value=key;nodes.vis.value=i;nodes.vis.input()
 assert(!nodes.bars.innerHTML.includes('NaN'))
 if(i===0)assert.equal(nodes.c4.textContent,'0,731050')
}
for(let i=0;i<=100;i++){
 nodes.eps.value=i;nodes.eps.input()
 assert(!nodes.curves.innerHTML.includes('NaN'))
 if(i===0)for(let str of ['7,407','4,664','3,978'])assert(nodes.rread.innerHTML.includes(str))
}
assert.equal((nodes.rread.innerHTML.match(/33,333/g)||[]).length,2)
console.log('OK: 505 phase settings, 101 noise settings, anchors, formulas and reference values')
