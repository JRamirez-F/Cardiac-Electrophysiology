"""Checkpoint 3.7a: export frozen atrial model and refined CVODE reference traces.
Run in cardiac-ap from cardiac_checkpoint_3_1. No archived model edits.
Supports the registry directory or its ZIP (including the uploaded short filename).
"""
import argparse
import hashlib
import json
import math
import platform
import shutil
import zipfile
from pathlib import Path

PROFILE = 'ATRIAL-AUTONOMIC-FILTER-0.1'
ROOT = PROFILE + '_registry'
MODEL = 'models/ATRIAL_AUTONOMIC_FILTER_0_1_candidate.mmt'
MODEL_SHA = '561406bf641e13666eda2f59be07aadaefae74351f5330ed223756fad98ad049'
SOURCE_SHA = '64689ae1c3daa8c0f5430818796bea60de88d39ceed17cf2cb8338f0f7d4e613'
STATIC_SHA = 'e32f3cabb6fb1a9963e6ac531a9563121c8a9bd5dd93ee0ed365b4a5e55685c2'
SUMMARY = 'evidence/atrial_autonomic_summary.json'
SUMMARY_SHA = '29cbbbbe0eb2b263c55b50e4ee05d08466ff8bd35408462da09d4f362ab1758b'
START = 'startup_state_825ms.json'
START_SHA = '1cc6aafddea6e606809eb65da1f00c2c133cf02472ce5371256e7762423e6980'
BATH = {'ion.K_o':5.4, 'ion.Ca_o':1.8, 'ion.Na_o':140.0}
COMMANDS = {'mode.beta_command':0., 'ikach.cch_command':0., 'mode.beta_tau':5000., 'ikach.cch_tau':1000., **BATH}
OUTPUTS = ['membrane.i_ion','stimulus.i_stim','ina.INa','inal.INaL', 'ical.ICaL',
           'ical.ICaL_Ca','ical.ICaL_Na','ical.ICaL_K','ito.Ito','ikur.IKur',
           'ikr.IKr','iks.IKs','ik1.IK1','ikach.IKACh','ikach.Act','inak.INaK',
           'inaca.INaCa','serca.J_serca','ryr.J_SRCarel','rev.EK','rev.ENa_jn','rev.ENa_sl']
SOLVER = {'atol':1e-10,'rtol':1e-10,'max_step_ms':.05}
WIDTH = .5
OFFSET = 50.

def sha(b): return hashlib.sha256(b).hexdigest()
def require(ok, message):
    if not ok: raise RuntimeError(message)
def dump(p, obj):
    p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def registry(path):
    if path.is_dir():
        def read(k): return (path/k).read_bytes()
        manifest=json.loads(read('manifest.json'))
        files={k:read(k) for k in manifest['files']}
    else:
        with zipfile.ZipFile(path) as z:
            require(z.testzip() is None,'Corrupt ZIP')
            manifests=[n for n in z.namelist() if n== 'manifest.json' or n.endswith('/manifest.json')]
            require(len(manifests)==1,'Expected one registry manifest')
            prefix=manifests[0][:-len('manifest.json')]
            manifest=json.loads(z.read(manifests[0]))
            files={k:z.read(prefix+k) for k in manifest['files']}
    require(manifest['profile']==PROFILE,'Unexpected registry profile')
    for k,h in manifest['files'].items(): require(sha(files[k])==h,'Hash mismatch: '+k)
    for k,h in [(MODEL,MODEL_SHA),('models/voigt-2013_source.mmt',SOURCE_SHA),('models/ATRIAL_BETA_0_1_candidate.mmt',STATIC_SHA),(SUMMARY,SUMMARY_SHA),(START,START_SHA)]:
        require(sha(files[k])==h,'Wrong frozen artifact: '+k)
    startup=json.loads(files[START]); evidence=json.loads(files[SUMMARY]); names=startup['state_order']
    require(len(names)==42 and len(set(names))==42 and set(names)==set(startup['state']),'Wrong startup state layout')
    require(names==evidence['state_names'] and startup['state']==evidence['initial_state'],'Startup state differs from 3.5c')
    require(startup['time_ms']==0 and startup['pacing']=={'BCL_ms':825,'offset_ms':50,'width_ms':.5,'amplitude_pA_per_pF':-50},'Unexpected startup pacing')
    require(all(math.isfinite(startup['state'][k]) for k in names),'Nonfinite startup state')
    return files,manifest,startup

def stage(name, cycles, bcl=825, dt=.25, **changes):
    return {'id':name,'cycles':cycles,'BCL_ms':bcl,'log_interval_ms':dt,'inputs':{**COMMANDS,**changes}}

# All sequences start independently at the same frozen startup state.
# Within a sequence the solver, clock and state vector are continuous.
SEQUENCES = {
 'baseline':[stage('baseline',4,dt=.05)],
 'autonomic':[
    stage('basal',4), stage('beta',12,**{'mode.beta_command':1.}),
    stage('combined',12,**{'mode.beta_command':1.,'ikach.cch_command':.125}),
    stage('cholinergic',12,**{'ikach.cch_command':.5}),
    stage('moderate_beta',12,**{'mode.beta_command':.5}), stage('washout',16)],
 'rate':[
    stage('basal',4),stage('rapid_325',16,325),stage('rapid_250',16,250),stage('recovery',8)],
 'bath':[
    stage('basal',4),stage('K7',6,**{'ion.K_o':7.}),stage('Ca12',6,**{'ion.Ca_o':1.2}),
    stage('Na120',6,**{'ion.Na_o':120.}),stage('washout',8)]}

def protocol(myokit, stages):
    p=myokit.Protocol(); t=0.; records=[]
    for a in stages:
        n=a['cycles']; bcl=a['BCL_ms']; pulses=[t+i*bcl+OFFSET for i in range(n)]
        for start in pulses: p.schedule(1.,start,WIDTH)
        duration=n*bcl
        records.append({**a,'start_ms':t,'end_ms':t+duration,'stimulus_times_ms':pulses,'stimulus_width_ms':WIDTH,'pace_level':1.})
        t+=duration
    return p,records

def run():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--registry',type=Path,help='Exact consolidated registry directory or ZIP')
    ap.add_argument('--out',type=Path,default=Path('checkpoint_3_7a_port_bundle'))
    ap.add_argument('--check-only',action='store_true')
    a=ap.parse_args()
    paths=[a.registry] if a.registry else [Path(ROOT),Path(ROOT+'.zip'),Path('ATRIAL-AUTONOMIC-FILTER-0.zip')]
    path=next((x for x in paths if x.exists()),None)
    require(path is not None,'Registry not found; supply --registry PATH')
    files,old_manifest,startup=registry(path)
    print(f'Archive verified: {len(old_manifest["files"])} manifest files; exact 42-state startup.',flush=True)
    import myokit
    import numpy as np
    m=myokit.parse_model(files[MODEL].decode('utf-8'));m.validate()
    states=[v.qname() for v in m.states()]; require(states==startup['state_order'],'MMT state order mismatch')
    x=[float(startup['state'][k]) for k in states]
    time=m.binding('time').qname(); pace=m.binding('pace').qname()
    require(time=='engine.time' and pace=='engine.pace','Unexpected bindings')
    for k,v in COMMANDS.items():
        q=m.get(k);require(q.is_literal() and abs(float(q.eval())-v)<1e-12,'Unexpected native input '+k)
    require(abs(float(m.get('stimulus.amplitude').eval())+50)<1e-12,'Unexpected pulse amplitude')
    names=list(dict.fromkeys([time,pace]+states+OUTPUTS))
    # Myokit cannot log constants (e.g. EK with fixed bath and Ki).
    # Reconstruct them from a clone with the actual stage inputs.
    constants=[k for k in names if m.get(k).is_constant()]
    dynamic_names=[k for k in names if k not in constants]
    def make(p):
        s=myokit.Simulation(m,p);s.set_state(x);s.set_tolerance(SOLVER['atol'],SOLVER['rtol']);s.set_max_step_size(SOLVER['max_step_ms']);return s
    def apply(s,values):
        for k,v in values.items(): s.set_constant(k,v)
    def record(s,duration,dt,inputs):
        t0=float(s.time());d=s.run(duration,log=dynamic_names,log_interval=dt).npview()
        z={k:np.asarray(d[k],dtype=np.float64).copy() for k in dynamic_names}
        if constants:
            cm=m.clone()
            for k,value in inputs.items(): cm.get(k).set_rhs(myokit.Number(value,cm.get(k).unit()))
            for k in constants: z[k]=np.full(len(z[time]),float(cm.get(k).eval()),dtype=np.float64)
        t=z[time];n=int(round(duration/dt));require(len(t)==n,'Unexpected sample count')
        require(np.allclose(t,t0+np.arange(n)*dt,rtol=0,atol=1e-6),'Unexpected time grid')
        require(all(np.isfinite(v).all() for v in z.values()),'Nonfinite log')
        require(np.isfinite(s.state()).all(),'Nonfinite endpoint')
        require(abs(s.time()-t0-duration)<1e-6,'Endpoint time mismatch')
        for k in ['sodium.Na_i','sodium.Na_jn','sodium.Na_sl','calcium.Ca_i','calcium.Ca_jn','calcium.Ca_sl','cabsr.Ca_sr']:
            require(np.min(z[k])>0,'Nonpositive sampled ion: '+k)
        return z
    # Compile CVODE and exercise all requested output variables before starting.
    p,_=protocol(myokit,[stage('preflight',1,dt=.05)]);s=make(p);apply(s,COMMANDS);z=record(s,825,.05,COMMANDS)
    v=z['membrane.V'];ca=z['calcium.Ca_i']*1e6; peak=float(v.max()); c_amp=float(ca.max()-ca.min())
    # The 3.5c native reference: peak 50.72 mV, Ca amplitude 259.09 nM.
    require(abs(peak-50.7232)<.5 and abs(c_amp-259.086)<2.,'Baseline regression failed')
    print(f'PREFLIGHT PASS: peak {peak:.4f} mV, Ca amplitude {c_amp:.4f} nM; {len(names)} logged variables.',flush=True)
    if a.check_only:return
    out=a.out; archive=Path(str(out)+'.zip');require(not out.exists() and not archive.exists(),'Output exists; choose --out NAME')
    out.mkdir(parents=True)
    for k in [MODEL,START,SUMMARY,'parameter_registry.json','beta_target_mapping.json']:
        (out/Path(k).name).write_bytes(files[k])
    shutil.copyfile(__file__,out/Path(__file__).name)
    result={'status':'CVODE_REFERENCE_EXPORT_IN_PROGRESS','profile':PROFILE,'model_sha256':MODEL_SHA,'startup_sha256':START_SHA,'validation_sha256':SUMMARY_SHA,
        'state_order':states,'initial_state':x,'time_qname':time,'pace_qname':pace,'logged_variables':names,'reconstructed_constant_variables':constants,
        'units':{k:str(m.get(k).unit()) if m.get(k).unit() is not None else None for k in names},
        'fixed_ions_mM':{'ion.K_i':120.,'ion.Cl_i':15.},'solver':{'name':'CVODE',**SOLVER},
        'environment':{'python':platform.python_version(),'myokit':myokit.__version__,'numpy':np.__version__},
        'protocols':{},'limitations':['Reference export, not browser validation.','Short rate and bath challenges are not long-term steady states.','Native singularities preserved; any port regularization requires separate analytic and trajectory validation.','Beta and CCh are normalized native commands, not ISO/ACh concentrations.']}
    for seq,stages in SEQUENCES.items():
        p,records=protocol(myokit,stages);s=make(p);rows=[]
        for r in records:
            before=list(map(float,s.state()));t0=float(s.time());require(abs(t0-r['start_ms'])<1e-6,'Sequence timing mismatch')
            if rows:require(rows[-1]['state_at_end']==before,'State discontinuity')
            apply(s,r['inputs']);print(f'{seq}/{r["id"]}: {r["cycles"]} cycles, BCL {r["BCL_ms"]} ms',flush=True)
            z=record(s,r['end_ms']-r['start_ms'],r['log_interval_ms'],r['inputs']);filename=seq+'_'+r['id']+'.npz';np.savez_compressed(out/filename,**z)
            # Include explicit end state; logs are start-inclusive/end-exclusive.
            rows.append({**r,'file':filename,'sha256':sha((out/filename).read_bytes()),'samples':len(z[time]),'state_at_start':before,'state_at_end':list(map(float,s.state()))})
        result['protocols'][seq]=rows
        dump(out/'port_manifest.json',result)
    result['status']='CVODE_REFERENCE_EXPORT_COMPLETE';result['files']={p.name:sha(p.read_bytes()) for p in out.iterdir() if p.name!='port_manifest.json'}
    dump(out/'port_manifest.json',result)
    shutil.make_archive(str(out),'zip',root_dir=out.parent,base_dir=out.name)
    print('Created:',archive.resolve(),flush=True)

if __name__=='__main__':run()
