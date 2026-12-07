from playwright.sync_api import sync_playwright
from pathlib import Path
import json
with sync_playwright() as p:
 b=p.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox']); pg=b.new_page(viewport={'width':1300,'height':1000}); errors=[];pg.on('pageerror',lambda e:errors.append(str(e)));pg.set_content(Path('ventricular_live.html').read_text());pg.wait_for_timeout(2000)
 result={}
 for rate in (60,150,240,60):
  pg.locator('#bpm').evaluate('(e,v)=>{e.value=v;e.dispatchEvent(new Event("input"))}',rate)
  start=pg.evaluate('getDiagnostics()');pg.wait_for_timeout(2500);end=pg.evaluate('getDiagnostics()');key=f'{rate}_{len(result)}';result[key]={'start':start,'end':end};print(key,end['diag']['recentComputeFactor'],end['display'],end['fps'],flush=True)
 pg.screenshot(path='preview.png');b.close();result['page_errors']=errors;Path('chromium_test.json').write_text(json.dumps(result,indent=2));print('errors',errors)
