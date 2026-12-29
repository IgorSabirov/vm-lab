const {readFileSync}=require("fs"),vm=require("vm"),assert=require("node:assert/strict")
const read=f=>readFileSync(__dirname+'/../'+f,'utf8')
const html=read('Reveal_906.html'),js=html.match(/<script>([\s\S]*?)<\/script>/)[1]
const ids=Array.from(html.matchAll(/ id="([^"]+)"/g)).map(x=>x[1])
assert.equal(ids.length,new Set(ids).size)
const m=Object.fromEntries(ids.map(x=>[x,{}]))
Object.assign(m.rs,{min:0,max:420,value:0})
Object.assign(m.ts,{min:0,max:25,value:21})
m.case.value='F';m.law.value='joint'
const c={document:{getElementById:x=>{assert(m[x]);return m[x]}}}
vm.runInNewContext(js,c,{timeout:2000})
assert.equal(m.tv.textContent,'1/32');assert.equal(m.tick.textContent,'Срез +9')
const raw=x=>read(x).trim().split('\n').slice(1).map(s=>s.split(','))
const f=raw('graph/data/trace.csv'),q=raw('forever/results/trace.csv'),p=raw('pairs/data/periodic.csv')
let n=0
for(let l of ['joint','plus','minus'])for(let k of ['F','infinite','18','90','90C']){
 m.law.value=l;m.law.onchange();m.case.value=k;m.case.onchange()
 m.earlier.onclick();m.minus.onclick();assert.equal(+m.ts.value,0)
 for(let i=0;i<=m.ts.max;i++){
 let t=Number(m.tick.textContent.split(' ')[1].replace('−','-')),row
 if(k==='F')row=f.find(x=>x[0]===l&&x[1]*x[4]===t).slice(8)
 else if(k==='infinite')row=q.find(x=>x[0]===l&&Number(x[2])===t).slice(5)
 else row=p.find(x=>x[0]===l&&Number(x[1])===t&&x[2]===k).slice(4,6)
 assert.equal(m.tv.textContent,row[0]);assert.equal(m.iv.textContent,row.at(-1)||'—')
 assert(!m.bars.innerHTML.includes('NaN'));m.plus.onclick();n++
 }
 m.target.onclick()
}
let a=raw('checks/main/tail.csv')
for(let j=0;j<=420;j++){m.rs.value=j;m.rs.oninput();assert.equal(m.rw.innerHTML.replace(/<\/?b>/g,''),a[j][2])}
assert.equal(n,3*(26+41+16+16+10))
console.log('PASS',n,'timeline views and',a.length,'ring states.')
