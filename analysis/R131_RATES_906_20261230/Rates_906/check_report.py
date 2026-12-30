"""Static HTML and JS data tests using Python's standard library and Node.js."""
from pathlib import Path
from html.parser import HTMLParser
import json,subprocess
from tempfile import TemporaryDirectory
class Audit(HTMLParser):
    def __init__(self):
        super().__init__();self.ids=set();self.href=[];self.count=0
    def handle_starttag(self,t,attrs):
        a=dict(attrs)
        if 'id'in a:
            assert a['id']not in self.ids;self.ids.add(a['id'])
        if t=='a' and a['href'].startswith('#'):self.href.append(a['href'][1:])
        if t=='table':self.count+=1;self.n=0
        if t=='tr':self.m=0
        if t in ['td','th']:self.m+=1
    def handle_endtag(self,t):
        if t=='tr':
            if not self.n:self.n=self.m
            assert self.m==self.n and self.m>0
fp=Path(__file__).resolve().parent/'Rates_906.html'
s=fp.read_text();p=Audit();p.feed(s)
assert set(p.href)<=p.ids and p.count>=20
pre='const els='+json.dumps({k:{}for k in p.ids})+';const document={getElementById:i=>els[i]};els.mask.value="0";els.lib.value="L";els.grid.value="3200";els.elem.selectedIndex=0;'
post="""
const assert=require('assert');
for(let i=0;i<3;i++){
    els.elem.selectedIndex=i;els.elem.onchange();
    assert.strictEqual(els.bars.innerHTML.match(/<i class/g).length,10);
    assert(!/NaN|Infinity/.test(els.bars.innerHTML));
}
for(let m of ['0','4'])for(let l of ['L','R'])for(let q of ['3200','1600','800']){
    els.mask.value=m;els.lib.value=l;els.grid.value=q;els.grid.onchange();
    assert.strictEqual(els.hotplot.innerHTML.match(/<circle/g).length,19);
    assert.strictEqual(els.hotvalues.innerHTML.match(/<td>/g).length,76);
    assert(!/NaN|Infinity/.test(els.hotplot.innerHTML+els.hotvalues.innerHTML));
}
"""
subprocess.run(['node','-'],input=pre+s.split('<script>')[1].split('</script>')[0]+post,text=True,check=True)
print(p.count,'tables, 3 channels, 12 cutoff views,',len(p.href),'anchors')
