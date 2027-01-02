// Offline functionality check. Run from the package with node test_report.js.
const fs=require('fs'),vm=require('vm'),assert=require('assert/strict')
const html=fs.readFileSync('Slice_906.html','utf8')
const H={value:'H'},C={value:'Y'}
const tbody={content:[],replaceChildren(){this.content=[]},insertRow(){let xs=[];this.content.push(xs);return {insertCell(){let cell={};xs.push(cell);return cell}}}}
const ctx={document:{querySelector:q=>({'#history':H,'#channel':C,'#rows':tbody})[q]}}
vm.createContext(ctx)
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx)
const names=html.split('<select id="history">')[1].split('</select>')[0].match(/<option>[^<]+/g).map(x=>x.slice(8))
let tests=0
for (let name of names) for(let k of ['Y','D','Li','He3']){
 H.value=name;C.value=k;H.onchange();C.onchange()
 assert(tbody.content.length>=8)
 for(let fields of tbody.content){
  assert.equal(fields.length,5)
  let [s,a,b,c]=fields.slice(1).map(x=>Number(x.textContent.replace('−','-').replace(',','.')))
  assert(Math.abs(s-a-b-c)<.0021)
 }
 if (name=='H' && k=='Y')assert.equal(tbody.content[0][1].textContent,'+342,829')
 if (name=='QD → H' && k=='Y')assert.equal(tbody.content[0][1].textContent,'−7,173')
 tests++
}
assert.equal(tests,36)
console.log('Verified',tests,'views and the sum of the three displayed windows.')
