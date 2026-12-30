"""Optional Chromium test of the local offline HTML panel."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import os
with sync_playwright() as pw:
    b=pw.chromium.launch(executable_path=os.getenv('CHROMIUM'),headless=True,args=['--no-sandbox','--disable-dev-shm-usage'])
    for w in (375,1280):
        page=b.new_page(viewport={'width':w,'height':900})
        errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(Path(__file__).with_name('Origin_906.html').resolve().as_uri())
        assert not errors,errors
        n=page.locator('#pair option').count()
        print(w,n,page.locator('#state').inner_text(),page.locator('#sides').inner_text(),flush=True)
        assert n==44 and page.locator('#line button').count()==16 and page.locator('details').count()==5
        assert '850240D000' in page.locator('#sides').inner_text()
        page.locator('#line button').nth(12).click()
        assert '10 / 9' in page.locator('#state').inner_text()
        if os.getenv('PANEL_DIR'):page.locator('#panel').screenshot(path=str(Path(os.environ['PANEL_DIR'])/f'panel{w}.png'))
        passed=page.evaluate("""()=>{
        for(const a of document.querySelectorAll('nav a'))if(!document.querySelector(a.hash))return false;
        const s=document.getElementById('pair'),p=document.getElementById('panel');
        for(let i=0;i<s.options.length;i++){
          s.selectedIndex=i;s.dispatchEvent(new Event('change'));
          for(const t of document.querySelectorAll('#line button')){t.click();if(p.textContent.includes('NaN')||p.textContent.includes('undefined'))return false;}
          if(p.scrollWidth>p.clientWidth+1)return false
        }
        for(const x of document.querySelectorAll('details'))x.open=true;
        return document.documentElement.scrollWidth<=window.innerWidth
        }""")
        assert passed and not errors,(passed,errors)
        page.close()
    b.close()
