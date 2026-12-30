/* Standalone test of all selectors and output rows with minimal DOM methods. */
const fs=require("fs"),vm=require("vm"),assert=require("assert")
const html=fs.readFileSync(__dirname+"/Layers_906.html","utf8")
let rows=[]
const body={set textContent(v){rows=[]},insertRow(){let r=[];rows.push(r);return {insertCell(){let c={};r.push(c);return c}}}}
const elements={out:{querySelector(q){assert.equal(q,"tbody");return body}}},options={}
for(const [_,id,items]of html.matchAll(/<select id="(\w+)">([\s\S]*?)<\/select>/g)){
  options[id]=Array.from(items.matchAll(/value="([^"]+)"/g),m=>m[1]);elements[id]={value:options[id][0]}
}
const dom={document:{getElementById:i=>elements[i]}}
const js=html.match(/<script>([\s\S]*?)<\/script>/)[1]
vm.runInNewContext(js+';this.viewdata=values',dom)
let count=0
for(const l of options.pair)for(const t of options.nr)for(const n of options.nn){
  elements.pair.value=l;elements.nr.value=t;elements.nn.value=n;elements.nn.onchange()
  assert.equal(rows.length,3);count++
  const view=rows.map(tr=>tr.map(c=>c.textContent))
  assert.deepEqual(view,dom.viewdata[l+"_"+n+"_"+t])
  if(l==="B−_conj"&&t==="L"&&n==="10") assert.equal(view[0][1],"+4,70590")
}
assert.equal(count,90)
console.log("Checked 90 selector combinations and 270 rows")
