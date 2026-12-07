from pathlib import Path
import json
p=Path(__file__).parent
worker='\n'.join((p/x).read_text() for x in ['model.js','engine.js','worker.js'])
html=(p/'template.html').read_text().replace('__WORKER_SOURCE__',json.dumps(worker).replace('</','<\\/'))
(p/'ventricular_live.html').write_text(html)
