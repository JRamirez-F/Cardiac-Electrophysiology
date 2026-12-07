"""Build optional long-run reference directly from the user's archived CVODE result."""
import argparse, pathlib, hashlib, zipfile, io, json, gzip
import numpy as np
TRACE_HASH='e5601a9f0aa4a05904263f7037e48130a2fe74e94be1604ed4f8f0db9873ad10'
p=argparse.ArgumentParser();p.add_argument('archive',type=pathlib.Path);p.add_argument('--out',type=pathlib.Path,default=pathlib.Path('auto_reference.json.gz'));a=p.parse_args()
seed=json.loads(pathlib.Path(__file__).with_name('automatic_S16_G40.json').read_text())['initial_state']
with zipfile.ZipFile(a.archive) as z:
 manifest=json.loads(z.read('sha256_manifest.json'));print('Manifest format:',type(manifest).__name__)
 data=z.read('traces/S16_G40_ultra.npz')
 # Registry hash, independent of manifest format.
 assert hashlib.sha256(data).hexdigest()==TRACE_HASH,'Trace SHA-256 mismatch'
 with np.load(io.BytesIO(data)) as d:
  v=d['Vm_mV'];time=d['time_ms']; assert v.shape==(160000,20) and np.allclose(time,np.arange(160000)*.05,rtol=0,atol=1e-8)
  assert np.max(np.abs(v[0]-np.asarray(seed)[[46*j if j<8 else 368+45*(j-8) for j in range(20)]]))<1e-8
  obj={'name':'auto_S16_G40','G':40,'drive':0,'source':16,'seed':seed,'dt':.05,'n':len(v),'ref':v.T.tolist()}
  with gzip.open(a.out,'wt',compresslevel=5) as f:json.dump(obj,f,separators=(',',':'))
print('Prepared',a.out)
