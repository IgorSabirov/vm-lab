const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert')
const html=fs.readFileSync(require('node:path').join(__dirname,'..','Balance906.html'),'utf8')
let boxes={},frames=0
for(let m of html.matchAll(/\bid="([^"]+)"/g)){assert(!boxes[m[1]]);boxes[m[1]]={hidden:true,disabled:false}}
const data=JSON.parse(fs.readFileSync(require('node:path').join(__dirname,'..','results','read_delay.json'),'utf8'))
boxes.example.value='MCRHPi';boxes.sign.value='1'
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],{document:{getElementById:x=>boxes[x]}})
assert(!boxes.viewer.hidden)
for(let sign of ['1','-1'])for(let [example,d] of Object.entries(data[sign])){
 boxes.sign.value=sign;boxes.example.value=example
 boxes.example.onchange()
 assert.equal(+boxes.slider.value,d.free.length-1)
 boxes.jump.onclick()
 if(sign==='1')boxes.next.onclick()
 assert.match(boxes.status.textContent,/Длины разошлись/)
 assert(boxes.next.disabled)
 for(let i=d.joint.length-1;i>=0;i--){
  frames++
  assert.equal(+boxes.slider.value,i)
  assert.equal(boxes.prev.disabled,i===0)
  assert.equal(boxes.next.disabled,i===d.joint.length-1)
  let v=[...boxes.rows.innerHTML.matchAll(/<code>([^<]+)<\/code>/g)].map(m=>m[1])
  let [time,a,x,b,y]=d.joint[i],ref=[a,b,x,y,String(a.length),String(b.length)]
  if(d.free[i])ref.push(...d.free[i].slice(-2))
  assert.deepStrictEqual(v,ref)
  if(i)boxes.prev.onclick()
 }
}
console.log('Verified '+frames+' frames, eight cases.')
