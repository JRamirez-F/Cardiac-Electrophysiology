"""Private RC02c smoke test. Requires Playwright and Chromium. No model changes."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import threading, http.server, functools, json, os, shutil
R=Path(__file__).resolve().parent
folder=R/'release_reference'; filename='Cardiac_v070o_RC02c_EN_ES.html'
server=http.server.ThreadingHTTPServer(('127.0.0.1',0),functools.partial(http.server.SimpleHTTPRequestHandler,directory=str(folder)))
threading.Thread(target=server.serve_forever,daemon=True).start()
url=f'http://127.0.0.1:{server.server_port}/{filename}'
results={}; errors=[]; imgs=R/'documentation/website/screenshots'; imgs.mkdir(parents=True,exist_ok=True)
# Route the test URL inside Playwright; no external web server is required.
try:
 with sync_playwright() as p:
  exe=os.getenv('CHROMIUM_PATH') or shutil.which('chromium'); browser=p.chromium.launch(executable_path=exe or None,args=['--no-sandbox']); page=browser.new_page(viewport={'width':1500,'height':1000});page.on('pageerror',lambda e: errors.append(str(e)));page.on('dialog',lambda d:d.accept())
  page.route("**/"+filename+"*",lambda route:route.fulfill(status=200,content_type="text/html",body=(folder/filename).read_bytes()))
  page.goto(url); page.wait_for_timeout(500)
  results['default_english']=page.locator('html').get_attribute('lang')=='en';results['language_choice']= 'Choose your language' in page.locator('#tourTitle').inner_text();page.screenshot(path=str(imgs/'language_choice.png'))
  page.locator('#tourDemo').click();page.wait_for_url('**?lang=es'); page.wait_for_timeout(500);results['spanish']=page.locator('html').get_attribute('lang')=='es';results['spanish_tutorial']=page.locator('#tourTitle').inner_text();page.screenshot(path=str(imgs/'tutorial_es.png'))
  page.locator('#tourSkip').click();page.wait_for_timeout(300);page.locator('#pause').click();page.wait_for_timeout(12000);results['spanish_status']=page.locator('#status').inner_text();results['spanish_clock']=page.locator('#clock').inner_text();page.screenshot(path=str(imgs/'overview_es.png'));page.locator('#pause').click()
  page.goto(url);page.wait_for_timeout(300);results['fresh_landing_english']=page.locator('html').get_attribute('lang')=='en';page.locator('#tourNext').click();page.locator('#tourSkip').click();page.locator('#pause').click();page.wait_for_timeout(12000);results['english_status']=page.locator('#status').inner_text();results['english_clock']=page.locator('#clock').inner_text();page.screenshot(path=str(imgs/'overview_en.png'));page.locator('#pause').click()
  results['page_errors']=errors;browser.close()
finally:
 server.shutdown();(R/'validation/browser_smoke_REL01.json').write_text(json.dumps(results,indent=2,ensure_ascii=False),encoding='utf-8');print(json.dumps(results,indent=2,ensure_ascii=False))
