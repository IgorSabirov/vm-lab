"""Optional smoke test for the local HTML, with Playwright and system Chromium."""
from playwright.sync_api import sync_playwright
from pathlib import Path
with sync_playwright() as playwright:
    browser=playwright.chromium.launch(executable_path='/usr/bin/chromium',args=['--no-sandbox'])
    page=browser.new_page(viewport={'width':390,'height':845})
    failures=[]
    page.on('pageerror', lambda err:failures.append(str(err)))
    page.goto(Path("M1_signs.html").resolve().as_uri())
    assert page.locator('#tim option').count()==136
    assert page.locator('#bits .on').count()==4
    assert page.locator('#best tr').count()==8
    assert page.evaluate('document.body.scrollWidth <= innerWidth')
    print(page.locator('#stats').inner_text())
    page.locator('#star').click()
    assert "0,4760018" in page.locator('#stats').inner_text()
    page.locator('#peak').click()
    assert "0,034801" in page.locator('#stats').inner_text()
    page.locator('#pair').select_option(index=0)
    page.locator('#peak').click()
    print(page.locator('#stats').inner_text())
    page.locator('#star').click()
    assert "0,4477880" in page.locator('#stats').inner_text()
    page.locator('#clear').click()
    page.locator('#bits button').nth(3).click()
    assert '50,00000000' in page.locator('#stats').inner_text()
    assert not failures, failures
    print('ok')
    browser.close()
