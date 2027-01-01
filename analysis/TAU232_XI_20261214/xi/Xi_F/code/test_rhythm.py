"""Offline page checks with synthetic choices. Optional playwright and local Chromium."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import os,sys, json
page_path=Path(__file__).resolve().parents[1]/'Rhythm.html'
with sync_playwright() as pw:
    br=pw.chromium.launch(executable_path=os.environ.get('XI_CHROMIUM','/usr/bin/chromium'),args=['--disable-gpu'])
    pg=br.new_page(viewport={'width':390,'height':820},has_touch=True,is_mobile=True)
    failures=[]
    pg.on('pageerror',lambda err:failures.append(str(err)))
    pg.goto(page_path.as_uri())
    pg.locator('#own').click()
    # Emulate only the timestamps. Both free entry and the seeded demonstration are tested.
    pg.evaluate("""()=>{let clock=0;const org=performance.now.bind(performance);performance.now=()=>clock;
    for(let p of demo){for(let t of p){clock=t*1800;document.querySelector('#tap').dispatchEvent(new PointerEvent('pointerdown'))}
    if(document.querySelector('#ok').disabled)throw Error('timings');document.querySelector('#ok').click()}
    performance.now=org}""")
    assert pg.evaluate('d.patterns.length===4 && d.mode==="own"')
    assert pg.locator('.choice').first.is_disabled()
    pg.locator('#all').click()
    pg.wait_for_timeout(600)
    pg.screenshot(path='/tmp/xi_play.png')
    pg.wait_for_function('!document.querySelector(".choice").disabled', timeout=15000)
    print('Four pairs in real time. No errors.')
    pg.reload();pg.locator('#resume').click()
    # Accelerate remaining presentation frames using a synthetic requestAnimationFrame timestamp.
    pg.evaluate("""()=>{window.requestAnimationFrame=fn=>{fn(window.xt=(window.xt||0)+50)};document.querySelector('#all').click()}""")
    for i in range(24):
        assert pg.evaluate('!document.querySelector(".choice").disabled')
        pg.evaluate("""()=>{let q=d.schedule[d.trials.length];document.querySelectorAll(".choice")[q.order.indexOf((q.x+2)%4)].click()}""")
    assert pg.evaluate('score(d).every(a=>a.back&&a.stable&&a.f!==a.x)')
    assert pg.evaluate('document.documentElement.scrollWidth<=innerWidth')
    with pg.expect_download() as dl:pg.locator('#export').click()
    data=json.loads(dl.value.path().read_text())
    assert len(data['trials'])==24 and len(data['results'])==4
    print('Synthetic involution, JSON, restore OK')
    pg.locator('#new').click()
    pg.locator('#preset').click()
    pg.evaluate("""()=>{document.querySelector('#all').click();
    for(let i=0;i<24;i++){let q=d.schedule[i];document.querySelectorAll('.choice')[q.order.indexOf((q.x+1)%4)].click()}}""")
    assert pg.evaluate('score(d).every(a=>a.stable&&!a.back)')
    assert pg.evaluate('d.trials.forEach(a=>a.choice="none");score(d).every(a=>!a.stable&&!a.back)')
    assert pg.evaluate('d.trials.forEach(a=>a.choice=a.x);score(d).every(a=>a.stable&&a.back&&a.f===a.x)')
    assert pg.evaluate('d.trials.forEach(a=>a.choice=a.block>4?"unsure":a.x);score(d).every(a=>!a.stable&&!a.back)')
    assert not failures,failures
    print('Four-cycle, undefined, identity and failed held-out trials OK. All choices were simulated.')
    br.close()
