from pathlib import Path
from playwright.sync_api import sync_playwright
import os
with sync_playwright()as pw:
    b=pw.chromium.launch(executable_path=os.getenv('CHROMIUM'),headless=True,args=['--no-sandbox','--disable-dev-shm-usage'])
    for w in (375,1280):
        p=b.new_page(viewport={'width':w,'height':820})
        err=[];p.on('pageerror',lambda e:err.append(str(e)))
        p.goto(Path(__file__).with_name('Passage_906.html').resolve().as_uri())
        assert not err and p.locator('polyline').count()==2
        print(w,p.locator('#info').inner_text())
        if os.getenv('SCREEN'):p.locator('#plot').screenshot(path=os.path.join(os.environ['SCREEN'],f'{w}.png'))
        for i in range(4):
            p.locator('#seed').select_option(index=i)
            assert p.evaluate("""()=>{const t=document.getElementById('moment');t.value='4096';t.dispatchEvent(new Event('input'));return document.getElementById('cursor').textContent.includes('2,000000')}""")
            p.locator('#reset').click()
            assert 'NaN' not in p.locator('#plot').inner_text()
        assert p.evaluate("""()=>{for(let e of document.querySelectorAll('details'))e.open=true;
        return [...document.querySelectorAll('nav a')].every(e=>document.getElementById(e.hash.slice(1)))&&document.documentElement.scrollWidth<=window.innerWidth}""")
        assert not err
        p.close()
    b.close()
