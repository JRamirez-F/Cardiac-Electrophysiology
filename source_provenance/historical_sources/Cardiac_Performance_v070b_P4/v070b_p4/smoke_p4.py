import json,pathlib,threading,functools,http.server
from playwright.sync_api import sync_playwright
root=pathlib.Path(__file__).parent
server=http.server.ThreadingHTTPServer(('127.0.0.1',0),functools.partial(http.server.SimpleHTTPRequestHandler,directory=str(root)));threading.Thread(target=server.serve_forever,daemon=True).start()
with sync_playwright() as p:
 browser=p.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox'])
 page=browser.new_page();errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.set_content((root/'cardiac_performance_v070b_P4.html').read_text());page.locator('[data-run=quick]').click();page.wait_for_function("document.getElementById('status').textContent.startsWith('Completed')",timeout=60000);a=page.evaluate('results');assert len(a)==6 and all(x['pass'] for x in a),a;page.locator('[data-run=forward]').click();page.wait_for_function("document.getElementById('status').textContent.startsWith('Completed')",timeout=120000);b=page.evaluate('results');assert len(b)==6 and all(x['pass'] for x in b),b;assert not errors,errors;print(json.dumps({'quick':a,'forward':b,'page_errors':errors},indent=2));browser.close()
