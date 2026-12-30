"""Check all selectors and phase control in Node, without a browser or any network calls."""
import subprocess
from pathlib import Path
p=Path('Echo_906.html').read_text().split('<script>')[1].split('</script>')[0]
a="""
const assert=require('node:assert/strict');
const dom={};
const document={getElementById:k=>dom[k]??(dom[k]={style:{},addEventListener:()=>{}}),querySelectorAll:()=>[]};
for(const [k,v]of Object.entries({theta:'90',sa:'A+',nu:'D',pair:'MH',tab:'L',fb:'A+',ft:'L',fm:'1',pb:'A+',pt:'L',pm:'i'}))document.getElementById(k).value=v;
"""
b="""
assert(dom.ptable.innerHTML.includes('630,915'));assert(dom.ftab.innerHTML.includes('0,064292'));assert(dom.fs.innerHTML.includes('9508,66'));
function check(){let r=JSON.stringify(dom);assert(!/NaN|Infinity|undefined/.test(r))}
for(let x=-180;x<=180;++x){dom.theta.value=x;phase();check()}
for(let s of ['A+','A−'])for(let t of ['L','R'])for(let c of ['D','Y','Li'])for(let p of ['VQ','VM','VH','QM','QH','MH']){
 dom.sa.value=s;dom.tab.value=t;dom.nu.value=c;dom.pair.value=p;amplitude();check()
}
for(let w of ['A+','A−','B+','B−'])for(let t of ['L','R']){
 dom.fb.value=dom.pb.value=w;dom.pt.value=dom.ft.value=t;
 for(let z of ['real','i','echo','same','22','44','sym']){dom.pm.value=z;transfer();check()}
 for(let i=0;i<4;i++){dom.fm.value=i;fitview();check()}
}
console.log('72 scans, 32 fits, 56 comparisons, 361 phases verified')
"""
r=subprocess.run(['node'],input=a+p+b,text=True,capture_output=True)
if r.returncode:print(r.stderr[-1000:])
assert r.returncode==0
print(r.stdout)
