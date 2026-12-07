from pathlib import Path
import argparse, base64, hashlib, json, re, subprocess, tempfile
R=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--clang',default='clang');p.add_argument('--rebuild-wasm',action='store_true');p.add_argument('--output',default='build_output.html');a=p.parse_args()
sha=lambda b:hashlib.sha256(b).hexdigest()
wasm=(R/'engine/engine_ph01.wasm').read_bytes()
if a.rebuild_wasm:
 with tempfile.TemporaryDirectory() as t:
  out=Path(t)/'engine_ph01.wasm'
  subprocess.run([a.clang,'--target=wasm32','-O3','-msimd128','-ffp-contract=off','-fno-builtin','-nostdlib','-Wl,--no-entry','-Wl,--export-all','-Wl,--allow-undefined','-Wl,--export-memory','-o',str(out),'solver_ph01.c'],cwd=R/'engine',check=True)
  rebuilt=out.read_bytes(); print('Rebuilt WASM SHA256:',sha(rebuilt))
  if rebuilt!=wasm:raise SystemExit('WASM differs; no release generated. Investigate compiler or source changes.')
s=(R/'application_source/template.html').read_bytes().decode()
for n in ('upstreamSource','pvjSource'):
 w=(R/'application_source'/(n+'.js')).read_bytes().decode()
 if n=='pvjSource':
  w,count=re.subn(r"atob\('([A-Za-z0-9+/=]+)'\)",lambda m:"atob('"+base64.b64encode(wasm).decode()+"')",w,count=1)
  if count!=1:raise SystemExit('WASM insertion point missing')
 original=(R/'application_source'/(n+'.original.json')).read_bytes().decode()
 token=original if json.loads(original)==w else json.dumps(w,ensure_ascii=True)
 assert s.count('@@'+n+'@@')==1
 s=s.replace('@@'+n+'@@',token)
out=Path(a.output).resolve(); ref=R/'release_reference/Cardiac_v070o_RC02c_EN_ES.html'
if out==ref.resolve():raise SystemExit('Refusing to overwrite frozen reference')
if out.exists():raise SystemExit('Output already exists; choose a fresh path')
out.write_bytes(s.encode()); print('HTML SHA256:',sha(out.read_bytes()));print('Exact frozen reference match:',out.read_bytes()==ref.read_bytes())
