"""Optional local browser test. Set CHROMIUM if the executable path differs."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import os
with sync_playwright()as p:
 b=p.chromium.launch(executable_path=os.environ.get('CHROMIUM','/usr/bin/chromium'),args=['--no-sandbox'])
 page=b.new_page(viewport={'width':390,'height':835},locale='ru-RU')
 errs=[]
 page.on('pageerror',lambda e:errs.append(str(e)))
 page.goto(Path(__file__).resolve().with_name('Reach_906.html').as_uri())
 assert 'M14' in page.locator('#out').inner_text()
 if 'REACH_SHOT' in os.environ:page.screenshot(path=os.environ['REACH_SHOT'])
 for v,n in zip(['b','c','pass','all'],[6,5,11,30]):
    page.select_option('#filter',v)
    assert page.locator('#registry tbody tr:visible').count()==n
 assert page.evaluate('''() => {let n=0;for (let k of Object.keys(keys)){
 const id=keys[k]; k.split('/').forEach((s,j)=>document.getElementById(['sign','p','c','j'][j]).value=s);
 display();let t=document.getElementById('out').innerText;
 if(/NaN|undefined/.test(t)||!t.startsWith(id==='0'?'g = 0':id)) throw Error(k+' '+t);n++}return n}''')==1152
 for w in (360,390,680,1240):
    page.set_viewport_size({'width':w,'height':840})
    assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')
 assert not errs,errs
 print('OK. 1152 orbit choices, 4 filters and 4 widths.')
 b.close()
