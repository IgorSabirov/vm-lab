// Offline data and control test with a small DOM stand-in, not a browser rendering.
const html = require('fs').readFileSync('Recovery_906.html','utf8')
const assert=require('assert/strict')
const ui={}
for(const k of ['pair','dir','law','scale','tick','state','early','graph','time','back','next','read'])ui[k]={setAttribute(){},stepDown(){this.value--},stepUp(){this.value++}}
for(const k of ['pair','dir','tick'])ui[k].value='1'
ui.scale.value='12'
ui.law.value='G'
const window={},document={getElementById:id=>ui[id]}
eval(html.split('<script>')[1].split('</script>')[0])
assert(ui.read.innerHTML.includes('23')&&ui.read.innerHTML.includes('22'))
let count=0
for(const width of [337,780])for(const k of ['0','1'])for(const s of ['1','-1'])for(const l of ['S','G'])for(const scale of ['12','64','all']){
 ui.graph.clientWidth=width;ui.pair.value=k;ui.dir.value=s;ui.law.value=l;ui.scale.value=scale
 for(let t of [0,1,2,5,6,12,scale==='all'?(l==='G'?4096:512):+scale]){
  ui.tick.value=t;ui.tick.oninput()
  assert(!/undefined|NaN|Infinity/.test(ui.read.innerHTML+ui.graph.innerHTML+ui.state.innerHTML))
  assert(ui.time.textContent==='t = '+t*(+s))
  assert(ui.early.hidden===(t>12))
  count++
 }
}
console.log(count,'interface cases passed')
