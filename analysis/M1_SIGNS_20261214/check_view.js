// Local interaction test under Node, without a browser or network.
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict')
class El{
    constructor(){this.children=[];this.selectedIndex=0;this.value='';this.innerHTML=''}
    append(a){this.children.push(a)}
    add(a){this.append(a)}
    setAttribute(n,v){this[n]=v}
    click(){this.onclick()}
}
const html=fs.readFileSync('M1_signs.html','utf8')
const elements=Object.fromEntries([...html.matchAll(/ id="([^"]+)"/g)].map(e=>[e[1],new El()]))
const context={document:{getElementById:id=>elements[id],createElement:()=>new El()},Option:class {}}
vm.createContext(context)
vm.runInContext(html.split('<script>')[1].split('</script>')[0],context)
const el=elements
assert.equal(el.tim.children.length,136)
assert.equal(el.bits.children.length,7)
assert.match(el.stats.innerHTML,/50,99110743/)
for(let p of [0,1]){
  el.pair.selectedIndex=p
  el.star.click()
  assert.ok(el.stats.innerHTML.includes(p?'0,4760018':'0,4477880'))
  assert.ok(el.stats.innerHTML.includes('0,5160246'))
  el.peak.click()
  assert.ok(el.stats.innerHTML.includes(p?'0,0348010':'0,0024979'))
  for(let k=0;k<136;k++){
    el.tim.value=k;el.tim.onchange()
    assert.equal((el.best.innerHTML.match(/<tr /g)||[]).length,8)
    assert.ok(!el.stats.innerHTML.includes('NaN'))
    el.clear.click()
    el.bits.children[k%7].click()
    assert.equal((el.stats.innerHTML.match(/50,00000000/g)||[]).length,2)
  }
}
console.log('JS logic verified for both pairs and all 136 times.')

