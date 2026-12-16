import os,json
from pathlib import Path
from playwright.sync_api import sync_playwright
root=Path(__file__).resolve().parents[1]
with sync_playwright() as p:
    b=p.chromium.launch(executable_path=os.environ.get('CHROMIUM','/tmp/chromium'),args=['--disable-gpu'])
    page=b.new_page(viewport={'width':390,'height':844},is_mobile=True,has_touch=True)
    errors=[];page.on('pageerror',lambda e:errors.append(e))
    page.goto((root/'Snow.html').as_uri())
    def values():
        assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')
        return page.evaluate('exported.minutes')
    assert values()==[100,80,60,0]
    page.screenshot(path='/tmp/xi_snow_screen.png',full_page=True)
    page.select_option('#which','1');assert values()==[140,0,100,0]
    page.select_option('#life','15');assert values()==[60,0,180,0]
    page.select_option('#which','0');assert values()==[10,100,130,0]
    page.select_option('#life','0');page.click('#d1');assert values()[0]==108
    page.select_option('#which','1');assert values()[0]==115
    page.click('#d2');assert values()==[67,33,10,10],values()
    with page.expect_download() as file:
        page.click('#download')
    assert json.loads(Path(file.value.path()).read_text())['upper']==77
    page.fill('#csv','A;B;0;10;1\nA;B;7;9;0')
    page.click('#run');assert page.is_hidden('#view') and 'Пересечение' in page.inner_text('#error')
    page.fill('#csv','X;A;0;35;0\nX;B;0;32;?\nX;B;32;50;1')
    page.click('#run');assert values()==[0,3,0,57] and page.evaluate('exported.upper')==25
    page.set_viewport_size({'width':1200,'height':800});page.click('#d0');assert values()[0]==140
    assert not errors,errors
    print('Chromium',b.version,'mobile and desktop, 4 M0 cases, case 45, missing data, overlap rejection, JSON passed')
    b.close()
