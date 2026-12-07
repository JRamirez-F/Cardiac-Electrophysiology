"""Checkpoint 4.1: Inada 2009 rabbit AN/N/NH source audit and initial runs.
Requires Python, Myokit, NumPy, Matplotlib, and the existing CVODE compiler.
Native model time is seconds, voltage mV, membrane currents nA.
No physiological parameter fitting; stimulus-only derivatives are explicitly archived.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import traceback
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

REV = '48ca091bd032f42adeb41a5759a7b75ce243c10d'
OLD = '1cd9f1ff4db781512631853ae721990af01aa63c'
BASE = 'https://models.physiomeproject.org/workspace/inada_2009/rawfile/'
KINDS = {'AN': 40.0, 'N': 29.0, 'NH': 40.0}
NS = {'c': 'http://www.cellml.org/cellml/1.0#', 'm': 'http://www.w3.org/1998/Math/MathML'}
REF = {'original': 'https://doi.org/10.1016/j.bpj.2009.06.056',
       'reproducibility': 'https://doi.org/10.1371/journal.pone.0254749',
       'correction': 'https://github.com/PMR2/models.physiomeproject.org/issues/65',
       'independent_reference': 'https://github.com/CSchoel/inamo'}
SOLVERS = {'standard': {'abs_tol': 1e-9, 'rel_tol': 1e-8, 'max_step_s': 0.001},
           'refined': {'abs_tol': 1e-11, 'rel_tol': 1e-10, 'max_step_s': 0.0001}}
SAMPLE_S = 0.0001

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def dump(p, obj):
    Path(p).write_text(json.dumps(obj, indent=2, allow_nan=False), encoding='utf-8')

def filename(kind):
    return f'inada_{kind}_2009.cellml'

def acquire(kind, folder, rev):
    p = folder / filename(kind)
    url = BASE + rev + '/' + p.name
    if not p.exists():
        print('Downloading', url, flush=True)
        errors = []
        for candidate in (url, url.replace('models.physiomeproject.org', 'models.cellml.org')):
            try:
                req = urllib.request.Request(candidate, headers={'User-Agent':'Mozilla/5.0 (AVN scientific reference acquisition)'})
                with urllib.request.urlopen(req, timeout=30) as r:
                    raw = r.read()
                root = ET.fromstring(raw)
                if root.tag != '{'+NS['c']+'}model':
                    raise ValueError('Not a CellML 1.0 model')
                p.write_bytes(raw)
                break
            except Exception as exc:
                errors.append(str(exc))
        else:
            raise RuntimeError(f'Download failed: {errors}\nDownload the raw source manually: {url}\nSave it as {p.resolve()} and rerun.')
    root = ET.parse(p).getroot()
    if root.tag != '{'+NS['c']+'}model' or root.get('name') != f'inada_{kind}_model_2009':
        raise ValueError(f'Unexpected model identity in {p}: {root.tag}, {root.get("name")}')
    return p, root, url

def inventory(root):
    vals = {}
    for comp in root.findall('c:component', NS):
        for var in comp.findall('c:variable', NS):
            vals[comp.get('name')+'.'+var.get('name')] = dict(var.attrib)
    return vals

def canonical(node):
    # Ignore documentation, whitespace and attribute order; retain mathematical tree.
    return [node.tag, sorted(node.attrib.items()), (node.text or '').strip(), [canonical(x) for x in node]]

def math_inventory(root):
    return {c.get('name'): [canonical(m) for m in c.findall('m:math', NS)] for c in root.findall('c:component', NS)}

def compare_xml(old, new):
    a,b=inventory(old),inventory(new)
    ma,mb=math_inventory(old),math_inventory(new)
    return {'variable_changes': {k:{'old':a.get(k),'new':b.get(k)} for k in sorted(a.keys()|b.keys()) if a.get(k)!=b.get(k)},
            'components_with_math_tree_changes': [k for k in sorted(ma.keys()|mb.keys()) if ma.get(k)!=mb.get(k)],
            'scope': 'Structural XML comparison of variable attributes and MathML; not a full semantic or unit audit.'}

def collect_sources(root, legacy):
    src=root/'sources_2025'; src.mkdir(parents=True,exist_ok=True)
    prev=root/'sources_legacy'; prev.mkdir(exist_ok=True)
    audit={}
    for kind, expected in KINDS.items():
        p, xml, url=acquire(kind,src,REV)
        inv=inventory(xml)
        cap=inv['membrane.C']
        assert cap['units']=='microF', cap
        pf=float(cap['initial_value'])*1e6
        if abs(pf-expected)>1e-8:
            raise ValueError(f'{kind}: expected corrected capacitance {expected} pF, got {pf}; refusing to patch.')
        item={'source':url,'sha256':sha(p),'model_name':xml.get('name'),'capacitance_pF':pf,
              'source_path':str(p.relative_to(root)), 'membrane_variables':{k:v for k,v in inv.items() if k.startswith('membrane.')},
              'xml_variable_count':len(inv),'source_initial_values':{k:v for k,v in inv.items() if 'initial_value' in v}}
        if legacy:
            try:
                q, older, oldurl=acquire(kind,prev,OLD)
                item['legacy']={'source':oldurl,'sha256':sha(q),**compare_xml(older,xml)}
            except Exception as exc:
                item['legacy']={'error':str(exc)}
                print('Legacy comparison unavailable:', exc, flush=True)
        audit[kind]=item
        print(kind, f'{pf:g} pF', item['sha256'], flush=True)
    return audit

def registry(model, path):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['qname','unit','kind','rhs','native_initial','binding'])
        for v in model.variables(deep=True):
            w.writerow([v.qname(),str(v.unit()),'state' if v.is_state() else 'constant' if v.is_constant() else 'algebraic',
                        v.rhs().code(),v.initial_value().code() if v.is_state() else '',v.binding() or ''])

def save_model(myokit, m, path):
    myokit.save_model(str(path), m)

def make_trial(myokit, native, kind, paced):
    m=native.clone(); protocol=None; modification=[]
    names={v.qname() for v in m.variables(deep=True)}
    # Known exact CellML stimulus name. Stop on unknown mappings, never silently stimulate a different variable.
    stim=m.get('membrane.i_Stim') if 'membrane.i_Stim' in names else None
    if paced:
        if stim is None: raise ValueError(f'{kind} has no membrane.i_Stim; pacing mapping requires manual review')
        amp=m.get('membrane.stim_amplitude'); start=m.get('membrane.stim_start'); period=m.get('membrane.stim_period'); width=m.get('membrane.stim_duration')
        amplitude,offset,bcl,duration=[float(x.eval()) for x in (amp,start,period,width)]
        if not (amplitude<0 and 0<=offset<bcl and 0<duration<bcl): raise ValueError('Unexpected native pulse settings')
        if m.binding('pace') is not None: raise ValueError('Unexpected native pace binding; inspect import first')
        comp=m.add_component('checkpoint_protocol'); pace=comp.add_variable('pace');pace.set_rhs(0);pace.set_unit(myokit.units.dimensionless);pace.set_binding('pace')
        old=stim.rhs().code();stim.set_rhs(myokit.Multiply(myokit.Name(amp),myokit.Name(pace)))
        protocol=myokit.Protocol();protocol.schedule(1,offset,duration,bcl,0)
        modification.append({'variable':stim.qname(),'old_rhs':old,'new_rhs':stim.rhs().code(),'reason':'Explicit CVODE discontinuity events for native pulse train',
                             'amplitude_nA':amplitude,'offset_s':offset,'bcl_s':bcl,'width_s':duration})
    elif stim is not None:
        old=stim.rhs().code();stim.set_rhs(myokit.Number(0,stim.unit()))
        modification.append({'variable':stim.qname(),'old_rhs':old,'new_rhs':stim.rhs().code(),'reason':'Unstimulated isolated-cell trial'})
    else:
        # N has no built-in pulse in the published source; do not invent one.
        if any('stim' in v.lower() for v in names): raise ValueError('Unrecognized stimulus variable; inspect source')
    m.validate();return m,protocol,modification

def metrics(np, time, v):
    out={'min_mV':float(v.min()),'max_mV':float(v.max()),'final_mV':float(v[-1]),'max_sampled_dVdt_mV_per_ms':float(np.max(np.diff(v)/np.diff(time))/1000)}
    for level in (-20,0):
        ix=np.flatnonzero((v[:-1]<level)&(v[1:]>=level)); ts=time[ix]+(level-v[ix])*(time[ix+1]-time[ix])/(v[ix+1]-v[ix])
        out[str(level)+'mV_upcross_s']=ts.tolist();out[str(level)+'mV_cycle_lengths_ms']=(np.diff(ts)*1000).tolist()
    return out

def simulate(myokit,np,m,protocol,duration,mode,signals):
    settings=SOLVERS[mode];s=myokit.Simulation(m,protocol);s.set_tolerance(abs_tol=settings['abs_tol'],rel_tol=settings['rel_tol']);s.set_max_step_size(settings['max_step_s'])
    # Identical prescribed sample grid for standard/refined; no reset within a run.
    log=s.run(duration,log=signals,log_interval=SAMPLE_S).npview()
    z={k:np.asarray(log[k],dtype=float) for k in signals}
    if not all(np.all(np.isfinite(a)) for a in z.values()):raise ValueError('Nonfinite recording')
    final=np.asarray(s.state(),dtype=float)
    if not np.all(np.isfinite(final)):raise ValueError('Nonfinite final state')
    return z,final

def run(args):
    import myokit
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root=args.out;root.mkdir(parents=True,exist_ok=True)
    for n in ('models','registry','recordings'):(root/n).mkdir(exist_ok=True)
    report={'status':'SOURCE_AUDIT_PENDING','references':REF,'revision':REV,'species':'rabbit','myokit':myokit.__version__,
            'script_sha256':sha(__file__),'solver_settings':SOLVERS,'sample_interval_s':SAMPLE_S,
            'limitations':['Source acquisition is pinned to a PMR revision; no independently pre-established SHA256 yet.',
                           'Initial recordings only; no long-term convergence, no propagation or autonomic validation.',
                           'Comparison with original paper and InaMo trajectories remains a subsequent review.',
                           'Upcrossing counts are descriptive diagnostics, not a proof of regenerative capture.'], 'phenotypes':{}}
    report['source_audit']=collect_sources(root,not args.skip_legacy)
    models={}
    for kind in KINDS:
        path=root/report['source_audit'][kind]['source_path']; m=myokit.formats.importer('cellml').model(str(path));m.validate()
        v=m.get('membrane.V');c=m.get('membrane.C');t=m.time()
        if not v.is_state() or t is None or t.unit()!=myokit.units.s or v.unit()!=myokit.units.mV:
            raise ValueError(f'Unexpected time/voltage mapping for {kind}: {t}, {v}')
        if abs(float(c.eval())*1e6-KINDS[kind])>1e-8: raise ValueError('Imported capacitance differs from XML')
        save_model(myokit,m,root/'models'/f'{kind}_native.mmt');registry(m,root/'registry'/f'{kind}_native_equations.csv')
        states=[x.qname() for x in m.states()];currents=[x.qname() for x in m.variables(deep=True) if x.name().startswith('i_') and not x.is_constant() and not x.is_state()]
        calcium=[x.qname() for x in m.states() if 'ca' in x.name().lower()]
        report['phenotypes'][kind]={'state_count':len(states),'state_order':states,'native_initial_state':[float(x) for x in m.initial_values(as_floats=True)],
                                    'time_qname':t.qname(),'voltage_qname':v.qname(),'current_variables':currents,'calcium_named_states':calcium,
                                    'native_model_sha256':sha(root/'models'/f'{kind}_native.mmt'),'trials':{}}
        models[kind]=m
        print(kind,len(states),'states; time',t.qname(),'seconds',flush=True)
    report['status']='SOURCE_IMPORT_COMPLETE_REVIEW_PENDING';dump(root/'avn_summary.json',report)
    if args.check_only:
        print('Source and import checks complete. Run again without --check-only.');return
    fig,axes=plt.subplots(3,2,figsize=(12,9),layout='constrained')
    for row,(kind,native) in enumerate(models.items()):
        for col,paced in enumerate([False,True]):
            ax=axes[row,col];trial='native_pacing' if paced else 'unpaced'
            if kind=='N' and paced:
                ax.axis('off');ax.text(.5,.5,'N: native spontaneous activity\nPacing deferred to 4.2',ha='center',va='center',transform=ax.transAxes);continue
            print('Running',kind,trial,flush=True)
            m,protocol,changes=make_trial(myokit,native,kind,paced)
            save_model(myokit,m,root/'models'/f'{kind}_{trial}.mmt')
            t=m.time().qname();v='membrane.V';signals=list(dict.fromkeys([t]+[x.qname() for x in m.states()]+[x.qname() for x in m.variables(deep=True) if x.name().startswith('i_') and not x.is_constant() and not x.is_state()]))
            if m.binding('pace') is not None:signals.append(m.binding('pace').qname())
            duration=12.0 if paced else 10.0
            z,y=simulate(myokit,np,m,protocol,duration,'standard',signals)
            q,w=simulate(myokit,np,m,protocol,duration,'refined',signals)
            if z[t].shape!=q[t].shape or not np.allclose(z[t],q[t],rtol=0,atol=1e-10):raise ValueError('Solver sampling grid mismatch')
            diff={k:float(np.max(np.abs(z[k]-q[k]))) for k in signals}
            np.savez_compressed(root/'recordings'/f'{kind}_{trial}.npz',**z,final_state=y)
            np.savez_compressed(root/'recordings'/f'{kind}_{trial}_refined.npz',**q,final_state=w)
            met=metrics(np,z[t],z[v]); refined=metrics(np,q[t],q[v]); last=z[t]>=duration-3
            entry={'duration_s':duration,'changes_from_native':changes,'samples':len(z[t]),'metrics':met,'last_3s_metrics':metrics(np,z[t][last],z[v][last]),
                   'refined_metrics':refined,'solver_max_abs_native_units':diff,'end_state_abs_errors':dict(zip([x.qname() for x in m.states()],np.abs(y-w).tolist())),
                   'engineering_voltage_screen_0p1mV':diff[v]<=0.1,'matching_upcross_counts':all(len(met[f'{l}mV_upcross_s'])==len(refined[f'{l}mV_upcross_s']) for l in (-20,0)),
                   'state_ranges':{x.qname():[float(z[x.qname()].min()),float(z[x.qname()].max())] for x in m.states()},
                   'current_ranges_nA':{k:[float(z[k].min()),float(z[k].max())] for k in signals if k.rsplit('.',1)[-1].startswith('i_')}}
            report['phenotypes'][kind]['trials'][trial]=entry
            dump(root/'avn_summary.json',report)
            ax.plot(z[t],z[v],lw=.95,label='standard');ax.plot(q[t],q[v],ls='--',lw=.65,alpha=.7,label='refined');ax.set(title=f'{kind} | {trial.replace("_"," ")}',xlabel='Time (s)',ylabel='Vm (mV)');ax.grid(alpha=.2);ax.legend(loc='upper right',fontsize=8)
    fig.savefig(root/'avn_voltage.png',dpi=180);plt.close(fig)
    # Plot current traces in a late window; no conversion from native nA to density.
    fig,axes=plt.subplots(3,1,figsize=(11,9),layout='constrained')
    for ax,kind in zip(axes,KINDS):
        trial='unpaced' if kind=='N' else 'native_pacing';z=np.load(root/'recordings'/f'{kind}_{trial}.npz');t=report['phenotypes'][kind]['time_qname'];mask=z[t]>=z[t][-1]-2
        targets={'i_Na','i_CaL','i_Kr','i_to','i_f','i_K1','i_NaCa','i_p','i_ACh'}
        for k in z.files:
            if k.rsplit('.',1)[-1] in targets:ax.plot(z[t][mask],z[k][mask],label=k.rsplit('.',1)[-1],lw=.9)
        ax.set(title=f'{kind} | {trial}',xlabel='Time (s)',ylabel='Current (nA)');ax.grid(alpha=.2);ax.legend(ncol=5,fontsize=8)
        z.close()
    fig.savefig(root/'avn_currents.png',dpi=180);plt.close(fig)
    report['status']='INITIAL_RUN_COMPLETE_REVIEW_PENDING';dump(root/'avn_summary.json',report)
    shutil.copyfile(__file__,root/'run_checkpoint_4_1.py')
    manifest={str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.name!='manifest.json'};dump(root/'manifest.json',manifest)
    archive=root.parent/(root.name+'.zip')
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(root.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(root))
    print('Completed; send',archive.resolve(),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,default=Path('checkpoint_4_1_results'));ap.add_argument('--check-only',action='store_true');ap.add_argument('--skip-legacy',action='store_true',help='Skip optional download of the pre-correction source revision');args=ap.parse_args()
    try:run(args)
    except Exception:
        traceback.print_exc();raise SystemExit(1)
