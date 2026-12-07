#!/usr/bin/env python
"""PH-02c offline dynamic test, standard/refined frozen generated models. No clinical prediction."""
import argparse, gzip, hashlib, json, shutil, subprocess, time, traceback, zipfile
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent
SHA=lambda b:hashlib.sha256(b).hexdigest()
def dump(p,x): p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def load(p): return json.loads(p.read_text(encoding='utf-8'))
def req(ok,msg):
    if not ok: raise RuntimeError(msg)
LIMITS={'voltage_mV':.1,'calcium_nM':1.,'crossing_ms':.1}
def phase(t,b): return 'baseline' if t<=b[0]+1e-7 else 'exposure' if t<=b[1]+1e-7 else 'washout'
def cross(t,v,level=0,up=True):
    i=np.flatnonzero((v[:-1]<level)&(v[1:]>=level) if up else (v[:-1]>level)&(v[1:]<=level));return i+1,t[i]+(level-v[i])*(t[i+1]-t[i])/(v[i+1]-v[i])
def describe(t,v,ca,b,nodal):
    ix,ts=cross(t,v);out=[]
    for j,(i,at) in enumerate(zip(ix,ts)):
        l=max(int(np.searchsorted(t,at-200)),int(ix[j-1]) if j else 0);r=min(int(np.searchsorted(t,at+30,side='right')),int(ix[j+1]) if j+1<len(ix) else len(t));l=min(l,i-1);r=max(r,i+1)
        lo=l+int(np.argmin(v[l:i+1]));hi=i+int(np.argmax(v[i:r]));pre=float(v[lo]);peak=float(v[hi]);dv=float(np.max(np.diff(v[lo:hi+1])/np.diff(t[lo:hi+1]))) if hi>lo else 0.
        ok=pre<=(-30 if nodal else -45) and peak-pre>=35 and dv>=(1 if nodal else 10);apd=None
        if ok:
            end=int(ix[j+1]) if j+1<len(ix) else len(t);_,rep=cross(t[hi:end],v[hi:end],peak-.9*(peak-pre),False)
            if len(rep): apd=float(rep[0]-at)
        out.append(dict(t_ms=float(at),phase=phase(at,b),screen='waveform_screen_pass' if ok else 'unclassified_crossing',trough_mV=pre,peak_mV=peak,peak_ms=float(t[hi]),max_sampled_dvdt_mV_ms=dv,APD90_crossing_ms=apd))
    masks={'baseline':t<=b[0]+1e-7,'exposure':(t>b[0]+1e-7)&(t<=b[1]+1e-7),'washout':t>b[1]+1e-7}
    ranges={p:dict(samples=int(mask.sum()),min_V_mV=float(v[mask].min()),max_V_mV=float(v[mask].max()),min_Ca_nM=float(ca[mask].min()),max_Ca_nM=float(ca[mask].max()),Ca_range_nM=float(np.ptp(ca[mask]))) for p,mask in masks.items()}
    counts={p:{'zero_crossings':sum(x['phase']==p for x in out),'waveform_screen_pass':sum(x['phase']==p and x['screen']=='waveform_screen_pass' for x in out)} for p in masks}
    return dict(events=out,ranges=ranges,counts=counts)
def metrics(a,m):
    req(np.isfinite(a).all(),'Nonfinite recorded value');req(np.all(np.diff(a[:,0])>0),'Nonmonotonic sample grid')
    req(np.max(abs(a[:,0]-np.arange(len(a))*.2))<=1e-7,'Sample grid mismatch');req(abs(a[-1,0]-m['bounds'][2])<=1e-7,'Final sample mismatch')
    result={}
    for c in m['cells']:
        ca=a[:,c['ca']]*c['scale'];req(np.all(ca>0),'Nonpositive calcium: '+c['name']);result[c['name']]=describe(a[:,0],a[:,c['v']],ca,m['bounds'],c['nodal'])
    return result
def compare(a,b,m,ma,mb):
    req(a.shape==b.shape,'Trace dimensions differ');grid=float(np.max(abs(a[:,0]-b[:,0])));pc={}
    for c in m['cells']:
        name=c['name'];x,y=ma[name]['events'],mb[name]['events'];same=len(x)==len(y) and all(u['phase']==v['phase'] and u['screen']==v['screen'] for u,v in zip(x,y));tim=max((abs(u['t_ms']-v['t_ms']) for u,v in zip(x,y)),default=0.) if same else None
        pc[name]=dict(voltage_mV=float(np.max(abs(a[:,c['v']]-b[:,c['v']]))),calcium_nM=float(np.max(abs(a[:,c['ca']]-b[:,c['ca']]))*c['scale']),crossing_ms=tim,matched=same)
    same=all(x['matched'] for x in pc.values());ret=dict(voltage_mV=max(x['voltage_mV'] for x in pc.values()),calcium_nM=max(x['calcium_nM'] for x in pc.values()),crossing_ms=max(x['crossing_ms'] for x in pc.values()) if same else None,grid_ms=grid,matched=same,per_cell=pc)
    ret['pass']=same and grid<=1e-7 and all(ret[k]<=v for k,v in LIMITS.items());return ret

def worker_event_comparison(a,b):
    results={}
    for key in a:
        x,y=a[key],b.get(key,[])
        def split(e):return (e[0],e[1]) if isinstance(e,list) else (e,None)
        same=len(x)==len(y) and all(split(u)[1]==split(v)[1] for u,v in zip(x,y))
        err=max((abs(split(u)[0]-split(v)[0]) for u,v in zip(x,y)),default=0.) if same else None
        results[key]={'same_count_and_node_order':same,'max_time_error_ms':err,'pass':same and err<=LIMITS['crossing_ms']}
    return {'events':results,'pass':all(r['pass'] for r in results.values())}

def relay_review(m,metrics):
    e=m['events'];raw={ 'SAN':e['events'],'Atrium':e['atrialEvents']}
    for j,n in enumerate(['AN','N1','N2','N3','NH']):raw[n]=[a for a,k in e['avnEvents'] if k==j]
    for j in range(8):raw['P'+str(j+1)]=[a for a,k in e['pEvents'] if k==j]
    for j in range(12):raw['V'+str(j+1)]=[a for a,k in e['vNodeEvents'] if k==j]
    flags=[]
    for name,times in raw.items():
        sampled=metrics[name]['events']
        for t in times:
            near=min(sampled,key=lambda x:abs(x['t_ms']-t),default=None)
            if near is None or abs(near['t_ms']-t)>.2:flags.append({'cell':name,'t_ms':t,'reason':'No sample crossing within 0.2 ms'})
            elif near['screen']!='waveform_screen_pass':flags.append({'cell':name,'t_ms':t,'reason':'Crossing fails retrospective waveform screen'})
    return {'flags':flags,'note':'Descriptive audit only. Existing relay/illumination logic unchanged; any flags require waveform review.'}

def find_sources(root, dest):
    meta=load(R/'source_metadata.json');want={m['source_sha256']:r for r,m in meta.items()};found={};scanned=0;issues=[]
    # Only scan model-like file members; no extraction of large trace archives.
    suffixes={'.mmt','.txt','.cellml','.model'};maxsize=5_000_000
    def check(data,label):
        nonlocal scanned
        scanned+=1;h=SHA(data)
        if h in want and want[h] not in found:
            r=want[h];fn=r+'_exact_source.mmt';(dest/fn).write_bytes(data);found[r]={'file':fn,'sha256':h,'origin':label}
    for p in root.rglob('*'):
        if not p.is_file(): continue
        try:
            if p.suffix.lower() in suffixes and p.stat().st_size<=maxsize:check(p.read_bytes(),str(p.relative_to(root)))
            elif p.suffix.lower()=='.zip':
                with zipfile.ZipFile(p) as z:
                    for info in z.infolist():
                        if not info.is_dir() and Path(info.filename).suffix.lower() in suffixes and info.file_size<=maxsize:check(z.read(info),str(p.relative_to(root))+'::'+info.filename)
        except (OSError,zipfile.BadZipFile,RuntimeError) as e: issues.append({'file':str(p.relative_to(root)),'error':str(e)})
        if len(found)==len(want): break
    return {'scanned_candidates':scanned,'found':found,'missing':[r for r in meta if r not in found],'errors':issues,'scope':'Exact byte hash only. Recovered files are not independently validated by this scan.'}

def read_trace(p):
    m=load(p.with_suffix('.json'));f=p.with_suffix('.f64.gz');a=np.frombuffer(gzip.open(f,'rb').read(),dtype='<f8').reshape(m['rows'],len(m['columns']));return m,a,f

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--smoke',action='store_true');g=ap.add_mutually_exclusive_group();g.add_argument('--upstream-only',action='store_true');g.add_argument('--integrated-only',action='store_true');ap.add_argument('--source-root',type=Path,default=R.parent);ap.add_argument('--no-source-scan',action='store_true');args=ap.parse_args()
    base='PH02c'+('_smoke' if args.smoke else '')+('_upstream' if args.upstream_only else '_integrated' if args.integrated_only else '');name=base;idx=1
    while (R/(name+'_results')).exists() or (R/(name+'_review.zip')).exists():
        idx+=1;name=base+'_'+str(idx)
    out=R/(name+'_results');out.mkdir()
    report={'checkpoint':'PH-02c','scope':'Step refinement of frozen generated equations, integrated offline sensitivity. Not independent original-source CVODE or browser UI validation. No named drug presets.','sample_ms':.2,'limits':LIMITS,'smoke':args.smoke,'conditions':[],'errors':[],'source_hashes':{r:m['source_sha256'] for r,m in load(R/'source_metadata.json').items()},'waveform_screen':'Prior 200ms trough, peak within 30ms after crossing, amplitude >=35mV; nodal trough <=-30mV and sampled upstroke >=1mV/ms; working cells trough <=-45mV and upstroke >=10mV/ms. Not validated AP diagnosis or relay logic. APD90 is relative to this local trough and peak. Phase boundary sample is pre-commit.'};started=time.perf_counter();tracefiles=[];metadata=[];refs={};cases=[]
    if not args.integrated_only:
        for r,b in [('SAN',0),('Atrium',825),('Atrium',500)]:
            cases.extend((r,b,t) for t in (['control','ICaL'] if args.smoke else ['control','INa','ICaL','IKr']))
    if not args.upstream_only: cases.extend(('Integrated',0,t) for t in (['control','ICaL'] if args.smoke else ['control','INa','ICaL','IKr']))
    report['expected_conditions']=len(cases)
    try:
        man=load(R/'sha256_manifest.json');req(all(SHA((R/k).read_bytes())==v for k,v in man.items()),'Package integrity mismatch');report['verified_parent_files']=len(man)
        node=shutil.which('node');req(node,'Node.js not found. In cardiac-ap run conda install -c conda-forge nodejs, then retry.');report['node_version']=subprocess.check_output([node,'--version'],text=True).strip()
        report['source_recovery']={'skipped':True} if args.no_source_scan else find_sources(args.source_root.resolve(),out)
        for r,b,t in cases:
            tag=f'{r}_{b}_{t}';print(tag,flush=True);start=time.perf_counter()
            try:
                rec={'tag':tag,'region':r,'BCL_ms':b or None,'target':t,'retained_fraction':1 if t=='control' else .5};data={};ms={}
                for level in ('standard','refined'):
                    p=out/(tag+'_'+level);subprocess.run([node,str(R/'simulate.js'),r,str(b),t,level,'1' if args.smoke else '0',str(p)],check=True);m,a,f=read_trace(p);tracefiles.append(f);metadata.append(p.with_suffix('.json'));rec[level]={'trace':f.name,'trace_sha256':SHA(f.read_bytes()),'metadata':m,'metrics':metrics(a,m)};data[level]=a;ms[level]=m;print(' ',level,'complete',len(a),flush=True)
                req(ms['standard']['columns']==ms['refined']['columns'] and ms['standard']['bounds']==ms['refined']['bounds'],'Trace schema mismatch');rec['comparison']=compare(data['standard'],data['refined'],ms['standard'],rec['standard']['metrics'],rec['refined']['metrics']);
                if r=='Integrated':
                    rec['worker_event_comparison']=worker_event_comparison(ms['standard']['events'],ms['refined']['events']);rec['comparison']['pass'] &= rec['worker_event_comparison']['pass']
                    for level in ('standard','refined'):rec[level]['relay_review']=relay_review(ms[level],rec[level]['metrics'])
                group=(r,b);pre={k:a[a[:,0]<=ms[k]['bounds'][0]+1e-7].copy() for k,a in data.items()}
                if t=='control':refs[group]=pre
                else:
                    req(group in refs,'Control missing');errs={k:float(np.max(abs(a-refs[group][k]))) for k,a in pre.items()};req(all(v==0 for v in errs.values()),'Pre-intervention identity failed');rec['pre_intervention_max_abs_error']=errs
                rec['wall_s']=time.perf_counter()-start;report['conditions'].append(rec);print(' ',rec['comparison']['pass'],{k:rec['comparison'][k] for k in LIMITS},flush=True)
            except Exception as e: report['errors'].append({'tag':tag,'error':str(e),'traceback':traceback.format_exc()});print('REVIEW:',e,flush=True)
            dump(out/'summary.json',report)
    except Exception as e:report['errors'].append({'error':str(e),'traceback':traceback.format_exc()})
    report['runtime_s']=time.perf_counter()-started;report['pass']=not report['errors'] and len(report['conditions'])==len(cases) and all(c['comparison']['pass'] for c in report['conditions']);dump(out/'summary.json',report)
    compact={'summary.json':out/'summary.json','run_ph02c.py':R/'run_ph02c.py','simulate.js':R/'simulate.js','parent_manifest.json':R/'sha256_manifest.json','source_metadata.json':R/'source_metadata.json','PH02a_review_audit.json':R/'PH02a_review_audit.json','PH02b_r1_independent_audit.json':R/'PH02b_r1_independent_audit.json'}
    for r,x in report.get('source_recovery',{}).get('found',{}).items():compact['recovered_sources/'+x['file']]=out/x['file']
    # Full trace hashes also cover failed/partial cases that reached output creation.
    trace_hashes={p.name:SHA(p.read_bytes()) for p in tracefiles};dump(out/'trace_sha256.json',trace_hashes);compact['trace_sha256.json']=out/'trace_sha256.json'
    for suffix,full in [('_review.zip',False),('_full_evidence.zip',True)]:
        members=dict(compact)
        if full:members.update({'traces/'+p.name:p for p in tracefiles+metadata})
        with zipfile.ZipFile(R/(name+suffix),'w',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
            hashes={}
            for k,p in members.items():z.write(p,k);hashes[k]=SHA(p.read_bytes())
            z.writestr('sha256_manifest.json',json.dumps(hashes,indent=2))
    print('PASS:',report['pass'],'Upload:',R/(name+'_review.zip'),flush=True);return 0 if report['pass'] else 1
if __name__=='__main__':raise SystemExit(main())
