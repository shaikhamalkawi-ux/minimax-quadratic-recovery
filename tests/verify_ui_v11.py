"""Browser integration checks for the v1.1 presentation; scientific model unchanged."""
import csv, io, json, math, os, random
from pathlib import Path
from playwright.sync_api import sync_playwright
root=Path(__file__).resolve().parents[1]
html=(root/'docs/index.html').read_text()
assert html.split('/* MODEL_BEGIN */\n')[1].split('\n/* MODEL_END */')[0]==(root/'model.js').read_text().rstrip()
checks=0
with sync_playwright() as p:
    browser=p.chromium.launch(executable_path=os.environ.get('CHROMIUM_PATH','/usr/bin/chromium'),headless=True,args=['--no-sandbox'])
    page=browser.new_page(viewport={'width':1280,'height':1000},accept_downloads=True)
    errors=[];requests=[]
    page.on('pageerror',lambda e:errors.append(str(e)))
    page.on('request',lambda r:requests.append(r.url))
    page.set_content(html,wait_until='load')
    assert page.locator('#decision').inner_text().startswith('A convex-average report');checks+=1
    assert page.locator('#metrics .status').all_inner_texts()==['PASS · feasible','PASS · feasible','NOT FEASIBLE'];checks+=1
    assert '703.125' in page.locator('#metrics').inner_text();checks+=1
    assert '833.333' in page.locator('#metrics').inner_text();checks+=1
    assert page.locator('#plot polygon').count()==0;checks+=1
    assert page.locator('#envelopes tr').count()==3;checks+=1
    def read_report():
        with page.expect_download() as d:page.locator('#json').click()
        return json.loads(Path(d.value.path()).read_text())
    a=read_report();assert a['exact_decisions']['mixed'] and not a['exact_decisions']['single'];checks+=1
    assert a['optimal_radii_numerical']['free']==703.125;checks+=1
    with page.expect_download() as d:page.locator('#csv').click()
    rows=list(csv.DictReader(io.StringIO(Path(d.value.path()).read_text())))
    assert any(r['section']=='exact_decisions' and r['field']=='single' and r['value']=='false' for r in rows);checks+=1
    assert any(r['section']=='optimal_radii_numerical' and r['field']=='free' and r['value']=='703.125' for r in rows);checks+=1
    page.evaluate('window.print=()=>{window.printCalled=true}')
    page.locator('#print').click();assert page.evaluate('window.printCalled===true');checks+=1
    page.locator('#caseB').click();assert page.locator('#preferred-settings').evaluate('(e)=>e.open');checks+=1
    b=read_report();assert b['exact_decisions']['single'];checks+=1
    assert abs(b['minimum_change_numerical']['x']-70)<1e-8 and abs(b['minimum_change_numerical']['y'])<1e-8;checks+=1
    assert abs(b['minimum_change_numerical']['distance']-250)<1e-6;checks+=1
    assert page.locator('#plot polygon').count()>0;checks+=1
    page.locator('#caseC').click();c=read_report();assert c['exact_decisions']['mixedEqual'] and c['exact_decisions']['singleEqual'];checks+=1
    page.locator('[name=a]').fill('200');assert page.locator('#results').is_hidden() and page.locator('#stale').is_visible();checks+=1
    page.locator('button[type=submit]').click();assert 'Both observations' in page.locator('#error').inner_text();checks+=1
    page.locator('#caseA').click();page.locator('[name=eps]').fill('0');page.locator('button[type=submit]').click();assert 'No report class' in page.locator('#decision').inner_text();checks+=1
    assert all(not v for k,v in read_report()['exact_decisions'].items() if k in ['free','mixed','single']);checks+=1
    def run_values(vals):
        for k,v in vals.items():page.locator('[name='+k+']').evaluate('(e,v)=>{e.value=v}',str(v))
        page.locator('button[type=submit]').click();assert page.locator('#results').is_visible()
        return page.evaluate('report()')
    # Independent integer arithmetic for the new mean and preferred decisions and envelope clipping.
    rng=random.Random(121)
    for i in range(120):
        L=rng.randint(-100,100);G=rng.randint(1,120);a=rng.randint(0,G);b=rng.randint(0,G);px=rng.randint(-G,2*G);py=rng.randint(-G,2*G);eps=rng.randint(0,G*G)
        rr=run_values(dict(low=L,high=L+G,a=L+a,b=L+b,px=L+px,py=L+py,eps=eps));U=[(G+abs(a+b-G))**2,(G+abs(a-b))**2,(G+abs(a-b))**2];e=16*eps;d=(a-b)**2;mean=max(U[0],d,U[1]-d)
        assert rr['exact_decisions']['mean']==(mean<=e);checks+=1
        if 0<=px<=G and 0<=py<=G:
            Q=[(a+b-px-py)**2,(a-b+px-py)**2,(a-b-px+py)**2];cap=max(max(v,u-v) for v,u in zip(Q,U));assert rr['exact_decisions']['preferred']==(cap<=e);assert math.isclose(rr['preferred_cap_numerical'],cap/16,abs_tol=1e-9)
        else:assert rr['preferred_cap_numerical'] is None and not rr['exact_decisions']['preferred']
        checks+=1
        for u,en in zip(U,rr['indicator_envelopes_numerical']):
            assert en['maximum']==u/16 and en['low']==max(0,u-e)/16 and en['high']==min(u,e)/16 and en['nonempty']==(max(0,u-e)<=min(u,e));checks+=1
        assert rr['projection_candidates']<=40;checks+=1
    page.locator('#caseB').click()
    for width in (320,390,768,1280):
        page.set_viewport_size({'width':width,'height':844});assert page.evaluate('document.documentElement.scrollWidth <= innerWidth');checks+=1
    assert not errors,errors;checks+=1
    assert not [u for u in requests if u.startswith(('https:','http:'))];checks+=1
    browser.close()
print(json.dumps({'status':'PASS','checks':checks,'generated_cases':120,'widths':[320,390,768,1280],'scope':'UI integration, exports and new derived display calculations; no new experimental validation','external_network_requests':0,'model_embedded_identity':True},indent=2))
