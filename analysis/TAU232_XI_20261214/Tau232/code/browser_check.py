from playwright.sync_api import sync_playwright
import sys,csv,os
from pathlib import Path
base=Path(__file__).resolve().parents[1]
with sync_playwright() as p:
    b=p.chromium.launch(executable_path=os.getenv('CHROMIUM','/usr/bin/chromium'),args=['--no-sandbox'])
    for width,height in [(390,844),(1280,950)]:
        tab=b.new_page(viewport={'width':width,'height':height})
        errors=[];tab.on('pageerror',lambda e:errors.append(e))
        tab.goto((base/'Tau232.html').as_uri())
        assert tab.locator('option').count()==155
        assert tab.evaluate('document.documentElement.scrollWidth<=window.innerWidth')
        tab.get_by_text('Разные формы',exact=True).first.click()
        tab.locator('#last').click();assert 'нельзя' in tab.locator('#status').inner_text()
        tab.locator('button[data-word="111011000100"]').click()
        tab.locator('#forward').click();assert 'совпадают' in tab.locator('#status').inner_text()
        tab.locator('#word').fill('0000110111');tab.locator('form button').click()
        assert tab.locator('#tau').inner_text()=='1'
        tab.select_option('#preset','1010011010');assert tab.locator('#tau').inner_text()=='∞'
        tab.locator('#forward').click()
        if len(sys.argv)>1:tab.screenshot(path=sys.argv[1]+'/shot'+str(width)+'.png',full_page=True)
        got=tab.evaluate('''Array.from({length:1024},(_,i)=>{let s=i.toString(2).padStart(10,'0');let r=classify(s);return [s,r.t===Infinity?-1:r.t,r.e,r.p,r.a[r.e]]})''')
        with open(base/'runs/primary/old10.csv') as f:
            for g,y in zip(got,csv.DictReader(f),strict=True):
                assert g==[y['w'],int(y['tau_old']),int(y['preperiod']),int(y['period']),y['ultimate']]
        assert not errors,errors
        print(width,height,'1024 checks, buttons, entry, dropdown, no page overflow, browser',b.version)
    b.close()
