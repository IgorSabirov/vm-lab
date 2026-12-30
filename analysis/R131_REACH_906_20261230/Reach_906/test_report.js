// Local check of the report's data and JavaScript using Node.js. No network or browser.
const fs=require('fs'), assert=require('assert/strict'), vm=require('vm'), path=require('path')
process.chdir(__dirname)
const html=fs.readFileSync('Reach_906.html','utf8')
const els={}
for(const k of ['sign','p','c','j','out','filter']){
  assert(html.includes('id="'+k+'"'))
  els[k]={value:({sign:'-1',p:'9',c:'2',j:'8',filter:'b'})[k],addEventListener(_,f){this.change=f},set innerHTML(h){this.textContent=h.replace(/<[^>]*>/g,'')}}
}
const rows=Array.from(html.matchAll(/<tr data-b="(\d)" data-c="(\d)" data-pass="(\w+)">/g),m=>({dataset:{b:m[1],c:m[2],pass:m[3]}}))
const ctx={document:{getElementById:k=>els[k],querySelectorAll:q=>rows}}
vm.createContext(ctx)
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx)
assert(els.out.textContent.startsWith('M14'))
for(let [value,n]of [['b',6],['c',5],['pass',11],['all',30]]){
 els.filter.value=value;els.filter.change();assert.equal(rows.filter(r=>!r.hidden).length,n)
}
const ids={}
const csv=name=>fs.readFileSync('results/'+name+'.csv','utf8').trim().split(/\r?\n/g).slice(1).map(l=>l.split(','))
for(let r of csv('directions'))ids[r[0]+'|'+r[5]]=r[1]
let n=0
for(let r of csv('orbits')){
 for(let [i,k] of ['sign','p','c','j'].entries())els[k].value=r[i+1]
 els.j.change()
 let support=r.slice(5).map((x,i)=>+x?i:null).filter(x=>x!==null).join(' ')
 let label=support?ids[r[1]+'|'+support]:'g = 0'
 assert(els.out.textContent.startsWith(label),r.join(','))
 assert(!/NaN|undefined/.test(els.out.textContent));n++
}
assert.equal(n,1152)
console.log('OK. All 1152 inputs and 4 filters match the CSV data.')
