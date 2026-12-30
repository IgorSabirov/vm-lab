"""Optional script test with Node.js. No rendering or external resources."""
from pathlib import Path
import subprocess, re
p=Path('Four_906.html').read_text()
options=re.findall('value="([^"]+)"',p)
assert len(options)==16
js="""
const assert=require('node:assert').strict;
const boxes=Array.from({length:4},()=>({checked:true}));
const dom={branch:{value:'A+'},scenario:{value:'main'}};
const document={
  getElementById:n=>dom[n]??(dom[n]={}),
  querySelectorAll:n=>n=='input'?boxes:[]
};
"""+p.split('<script>')[1].split('</script>')[0]+"""
assert(dom.component.innerHTML.includes('3644,98'));
assert(dom.phase.innerHTML.includes('20,10'));
let n=0;
for(const a of symbols) for(const opt of OPTIONS){
 dom.branch.value=a;dom.scenario.value=opt;
 for(let i=0;i<16;i++){
  boxes.forEach((box,j)=>box.checked=!!(i>>j&1));
  render();
  let m=JSON.stringify(dom);
  assert(!m.includes('NaN')&&!m.includes('undefined'));
  assert.equal((dom.terms.innerHTML.match(/<tr/g)||[]).length,1+2**(i.toString(2).replaceAll('0','').length));
  n++;
 }
}
console.log(n);
""".replace('OPTIONS',str(options))
r=subprocess.run(['node'],input=js,text=True,capture_output=True)
if r.returncode:print(r.stderr[-1200:])
assert r.returncode==0 and int(r.stdout)==1024
print('1024 views checked')
