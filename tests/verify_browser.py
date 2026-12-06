"""Optional local Chromium UI smoke test (Playwright + Chromium)."""
from pathlib import Path
from playwright.sync_api import sync_playwright
root=Path(__file__).resolve().parents[1]
html=(root/'docs/index.html').read_text()
assert html.split('/* MODEL_BEGIN */\n')[1].split('\n/* MODEL_END */')[0]==(root/'model.js').read_text().rstrip()
with sync_playwright() as w:
    browser=w.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox'])
    page=browser.new_page(viewport={'width':1280,'height':1000});errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
    page.set_content(html,wait_until='load');assert 'no single-state report can' in page.locator('#decision').inner_text();assert '703.125' in page.locator('#metrics').inner_text();assert '833.333' in page.locator('#metrics').inner_text()
    page.locator('#caseB').click();assert '70, 0' in page.locator('#projection').inner_text();assert '250' in page.locator('#projection').inner_text();assert 'can meet' in page.locator('#decision').inner_text()
    page.locator('#caseC').click();assert 'exact equality' in page.locator('#premium').inner_text();page.locator('[name=a]').fill('200');page.locator('button[type=submit]').click();assert 'Both observations' in page.locator('#error').inner_text();assert page.locator('#results').is_hidden()
    page.locator('#caseA').click();assert page.locator('#results').is_visible();page.set_viewport_size({'width':390,'height':844});assert page.evaluate('document.documentElement.scrollWidth <= innerWidth');assert not errors,errors
    print('PASS: desktop/mobile UI, example switching, invalid-input handling, reset, embedded model identity, no JavaScript errors or horizontal page overflow.')
    browser.close()
