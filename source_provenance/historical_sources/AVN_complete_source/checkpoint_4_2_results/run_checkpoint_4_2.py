"""Checkpoint 4.2: isolated Inada AVN convergence, strength-duration and N pacing.
Run from cardiac_checkpoint_4_1, with checkpoint_4_1_results intact.
No native physiological coefficients changed. Only external stimulus adapters.
"""
import argparse, hashlib, json, zipfile, shutil
from pathlib import Path
import numpy as np

SUMMARY_SHA='f268e17512f31c5d2fa16fc50f3325559e3825c5a014bc08f5f6ba6710b9ae52'
MODELS={'AN':'1ce7f6524fe71e12e9b483c561c815a9a1336351f3d2688774367ab8840d248d',
        'N':'e72f60c660a72e88c0a6d9a720b8fd9c2ef4134af10c973d5107f3c96f329811',
        'NH':'f55ea652eb752f40ca30246d220cfca146c22d0ccdccd06a0b59148aae66cf65'}
SOURCES={'AN':'8797c05463304affac8ccb9d6a6604908acdb2792e118a7f78e6bbd8e71696f6',
         'N':'dea880443b48964fffc8a8506213f9b48e571aba5b4eace530fa9e0c4674e779',
         'NH':'96edbe75c8167af8a687ec9d4fa8e6ff899e92ad318b701e216bdb44dad26290'}
V='membrane.V'; C='membrane.C'; T='environment.time'
CA='intracellular_calcium_concentration.'
CA_NAMES=[CA+x for x in ('Cai','Casub','Ca_up','Ca_rel')]
CAPS={'AN':40,'N':29,'NH':40}
SOLVERS={'standard':(1e-9,1e-8,.001),'refined':(1e-11,1e-10,.0001)}
DT=.0001
# Engineering screens, not experimentally derived tolerances.
SCALES={V:.01,CA+'Cai':1e-6,CA+'Casub':1e-6,CA+'Ca_up':1e-4,CA+'Ca_rel':1e-4}

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2,allow_nan=False),encoding='utf-8')
def require_hash(p,h):
    if not p.is_file():raise FileNotFoundError(p)
    if sha(p)!=h:raise RuntimeError(f'Hash mismatch: {p}; retain original 4.1 files, do not overwrite.')
def preflight(root):
    require_hash(root/'avn_summary.json',SUMMARY_SHA)
    d=json.loads((root/'avn_summary.json').read_text(encoding='utf-8'))
    for k,h in MODELS.items():
        require_hash(root/'models'/f'{k}_native.mmt',h)
        require_hash(root/'sources_2025'/f'inada_{k}_2009.cellml',SOURCES[k])
        assert d['phenotypes'][k]['native_model_sha256']==h
        assert all(t['engineering_voltage_screen_0p1mV'] and t['matching_upcross_counts'] for t in d['phenotypes'][k]['trials'].values())
    return d

def adapter(myokit,native,kind):
    m=native.clone(); comp=m.add_component('cp42_input'); p=comp.add_variable('pace');p.set_rhs(0);p.set_unit(myokit.units.dimensionless);p.set_binding('pace')
    unit=myokit.parse_unit('nA'); expr=myokit.Multiply(myokit.Name(p),myokit.Number(1,unit))
    if kind=='N':
        i=comp.add_variable('i_stim');i.set_unit(unit);i.set_rhs(expr)
        v=m.get(V);old=v.rhs();v.set_rhs(myokit.Minus(old,myokit.Divide(myokit.Name(i),myokit.Name(m.get(C)))))
        changes={'variable':V,'old_rhs':old.code(),'new_rhs':v.rhs().code(),'reason':'New external current input for N; outward-positive convention, nA/uF = mV/s.'}
    else:
        i=m.get('membrane.i_Stim');old=i.rhs();i.set_rhs(expr)
        changes={'variable':i.qname(),'old_rhs':old.code(),'new_rhs':i.rhs().code(),'reason':'Replace native time condition with explicit signed pacing events.'}
    m.validate();return m,changes

def train(myokit,bcl,amp=-2,width=.001,offset=.1):
    p=myokit.Protocol()
    if bcl is not None:p.schedule(amp,offset,width,bcl,0)
    return p

def sim(myokit,m,p,mode='standard',state=None):
    s=myokit.Simulation(m,p);a,r,h=SOLVERS[mode];s.set_tolerance(abs_tol=a,rel_tol=r);s.set_max_step_size(h)
    if state is not None:s.set_state(list(state))
    return s

def observe(s,seconds,signals):
    z=s.run(seconds,log=signals,log_interval=DT).npview();z={k:np.asarray(z[k],dtype=float) for k in signals}
    if not all(np.isfinite(a).all() for a in z.values()):raise RuntimeError('Nonfinite recording')
    if not np.isfinite(s.state()).all():raise RuntimeError('Nonfinite end state')
    return z

def crossings(t,v,level=0):
    ix=np.flatnonzero((v[:-1]<level)&(v[1:]>=level));return t[ix]+(level-v[ix])*(t[ix+1]-t[ix])/(v[ix+1]-v[ix])

def beat(t,v,ca,a,b):
    mask=(t>=a)&(t<b);x=t[mask];y=v[mask];c=ca[mask]
    if len(x)<3:return None
    low=float(y.min());high=float(y.max());i=int(y.argmax()); target=high-.9*(high-low)
    j=np.flatnonzero((y[i:-1]>=target)&(y[i+1:]<target))+i
    # APD90 measured from maximum sampled upstroke, first downward repolarization.
    dv=np.diff(y)/np.diff(x)/1000; k=int(dv.argmax());apd=None
    if len(j) and j[0]>=k:
        q=int(j[0]); end=x[q]+(target-y[q])*(x[q+1]-x[q])/(y[q+1]-y[q]);apd=float((end-(x[k]+x[k+1])/2)*1000)
    return {'min_mV':low,'peak_mV':high,'max_dVdt_mV_ms':float(dv.max()),'APD90_from_max_dVdt_ms':apd,'Ca_min_nM':float(c.min()*1e6),'Ca_max_nM':float(c.max()*1e6),'Ca_amplitude_nM':float(np.ptp(c)*1e6),'zero_crossings':len(crossings(x,y))}

def scaled(names,a,b):
    diff={k:float(abs(x-y)) for k,x,y in zip(names,a,b)}
    scores={k:x/SCALES.get(k,1e-4) for k,x in diff.items()}
    return {'absolute':diff,'max_scaled':max(scores.values()),'worst_state':max(scores,key=scores.get),'screen_pass':max(scores.values())<=1}

def state_at(z,names,t):return [float(np.interp(t,z[T],z[k])) for k in names]
def ranges(z,names):return {k:[float(z[k].min()),float(z[k].max())] for k in names}

def adapt(myokit,m,kind,bcl,signals,out):
    names=[v.qname() for v in m.states()]; s=sim(myokit,m,train(myokit,bcl));
    # Fixed duration; report residual rather than asserting equilibrium from Vm alone.
    duration=120. if bcl is None else 150*bcl
    # For paced conditions phase matched boundary at multiples of BCL.
    checkpoints=[];last=None
    chunks=[duration/6]*6
    if bcl is not None:chunks=[25*bcl]*6
    for step in chunks:
        s.run(step,log=myokit.LOG_NONE); st=s.state();checkpoints.append({'t_s':s.time(),'state':list(st),'change_from_previous':None if last is None else scaled(names,st,last)});last=st
    initial=list(s.state()); start=s.time()
    # Standard and refined from identical adapted phase, same protocol phase (reset time to 0 in both).
    # start is exact multiple of BCL for paced cases; for unpaced models time-independent equations.
    span=4. if bcl is None else 6*bcl
    a=sim(myokit,m,train(myokit,bcl),state=initial); b=sim(myokit,m,train(myokit,bcl),'refined',initial)
    z=observe(a,span,signals);q=observe(b,span,signals)
    if z[T].shape!=q[T].shape or not np.allclose(z[T],q[T],atol=1e-10,rtol=0):raise RuntimeError('Grid mismatch')
    t=z[T];v=z[V];cross=crossings(t,v);rc=crossings(q[T],q[V]);cycles=np.diff(cross)*1000
    # For autonomous N use same phase (upward 0 mV crossing) on successive cycles.
    # Paced branches compare states exactly on paced phase boundaries, independent of capture.
    if bcl is None and kind=='N':
        phase=[state_at(z,names,c) for c in cross[-4:]]
        conv=[scaled(names,x,y) for x,y in zip(phase[:-1],phase[1:])]
        # Use diastolic minima to bracket whole spontaneous APs; a zero-crossing
        # window would split the upstroke and can corrupt the APD measurement.
        bounds=[]
        for left,right in zip(cross[:-1],cross[1:]):
            ix=np.flatnonzero((t>=left)&(t<right))
            if len(ix):bounds.append(float(t[ix[np.argmin(v[ix])]]))
    elif bcl is not None:
        phase=[state_at(z,names,c) for c in np.arange(0,span-0.5*DT,bcl)[-4:]]
        conv=[scaled(names,x,y) for x,y in zip(phase[:-1],phase[1:])];bounds=np.arange(.1,span,bcl)
    else:
        conv=[scaled(names,state_at(z,names,t[-1]-1),state_at(z,names,t[-1]))];bounds=[]
    metrics=[beat(t,v,z[CA+'Cai'],x,y) for x,y in zip(bounds[:-1],bounds[1:])]
    ca_ranges=ranges(z,CA_NAMES);gate_ranges=ranges(z,[k for k in names if k not in [V]+CA_NAMES]);positive=all(x[0]>0 for x in ca_ranges.values());gates=all(-1e-7<=x[0] and x[1]<=1+1e-7 for x in gate_ranges.values())
    label=kind+('_free' if bcl is None else f'_BCL{round(bcl*1000)}')
    np.savez_compressed(out/f'{label}.npz',**z)
    return {'label':label,'bcl_s':bcl,'adaptation_s':start,'checkpoints':checkpoints,'checkpoint_state_changes_phase_matched':bcl is not None or kind!='N','startup_state':initial,'state_order':names,'final_state':list(a.state()),'phase_residuals':conv,'convergence_screen':bool(conv) and all(c['screen_pass'] for c in conv),'calcium_ranges_mM':ca_ranges,'gate_ranges':gate_ranges,'positive_sampled_calcium':positive,'sampled_gates_valid':gates,'cross_s':cross.tolist(),'cycles_ms':cycles.tolist(),'beat_metrics':metrics,'solver':{'max_abs':{k:float(np.max(np.abs(z[k]-q[k]))) for k in signals},'cross_count':len(cross),'refined_cross_count':len(rc),'max_cross_time_error_ms':float(np.max(np.abs(cross-rc))*1000) if len(cross)==len(rc) and len(cross) else None,'screen_0p1mV':float(np.max(np.abs(v-q[V])))<=.1},'Vm_range_mV':[float(v.min()),float(v.max())]},z

def strength(myokit,m,state,kind,signals):
    # Independent rested-cell trials; inward pulse, no state changes between branches.
    # Bracket a post-pulse response, not a voltage crossing during stimulation alone.
    s=sim(myokit,m,myokit.Protocol(),state=state);widths=[.00025,.0005,.001,.002,.005,.01];result=[]
    def trial(amp,width):
        p=myokit.Protocol();p.schedule(-amp,.02,width);s.set_protocol(p);s.reset();s.set_state(state)
        z=observe(s,.22,[T,V]);t=z[T];v=z[V];post=t>=.02+width-1e-12;pre=float(v[t<.02][-1]);y=v[post];x=t[post]
        # Conservative engineering capture screen: overshoot after pulse, >=50 mV excursion,
        # at least 2 ms above -20 mV after pulse (avoids purely passive pulse crossings).
        above=float(np.count_nonzero(y>-20)*DT);peak=float(y.max());ok=peak>0 and peak-pre>=50 and above>=.002
        return {'amplitude_nA':amp,'post_peak_mV':peak,'pre_mV':pre,'post_above_minus20_ms':above*1000,'response_screen':bool(ok)}
    for w in widths:
        lo=0.;hi=4.;records=[trial(lo,w),trial(hi,w)]
        if records[0]['response_screen'] or not records[-1]['response_screen']:
            result.append({'width_ms':w*1000,'bracketed':False,'trials':records});continue
        for _ in range(13):
            mid=(lo+hi)/2;r=trial(mid,w);records.append(r)
            if r['response_screen']:hi=mid
            else:lo=mid
        result.append({'width_ms':w*1000,'bracketed':True,'lower_nA':lo,'upper_nA':hi,'threshold_charge_pC':hi*w*1000,'trials':records})
    return result

def run(args):
    d=preflight(args.previous);print('4.1 summary, source and model hashes verified.',flush=True)
    import myokit
    models={};changes={}
    for kind in MODELS:
        n=myokit.load_model(str(args.previous/'models'/f'{kind}_native.mmt'));n.validate();assert len(list(n.states()))==29
        assert [x.qname() for x in n.states()]==d['phenotypes'][kind]['state_order']
        assert n.time().unit()==myokit.units.s and n.get(V).unit()==myokit.units.mV
        assert abs(n.get(C).eval()*1e6-CAPS[kind])<1e-8
        m,change=adapter(myokit,n,kind);models[kind]=m;changes[kind]=change
        print(kind,'29 states, stimulus adapter valid',flush=True)
    if args.check_only:return
    out=args.out;out.mkdir(parents=True,exist_ok=True);raw=out/'recordings';raw.mkdir(exist_ok=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    report={'status':'RUNNING','parent_summary_sha256':SUMMARY_SHA,'script_sha256':sha(__file__),'myokit':myokit.__version__,'native_model_hashes':MODELS,'native_source_hashes':SOURCES,'stimulus_adapters':changes,'solver_settings':SOLVERS,'sample_interval_s':DT,'convergence_scales':{**SCALES,'other_states':1e-4},'design':{'adaptation':'120 s free or 150 paced cycles; six checkpoints; final 4 s or 6 cycles standard/refined from same adapted state.','pulse':'-2 nA, 1 ms, 100 ms offset. N external pulse is exploratory, not published native protocol.','strength_duration':'Independent rested branches; post-pulse overshoot criterion; brackets assume local monotonicity, not proven rheobase or refractory period.','limitations':['Rabbit native models, fixed intracellular sodium/potassium; only calcium/buffer state convergence assessed.','Phase residuals are sampled/interpolated and engineering screens, not exact fixed-point proof.','N slow pacing may compete with spontaneous activity; count crossings, do not force entrainment. N paced APD is descriptive only when there is a single AP per stimulus window.','No tissue coupling or physiological parameter changes.','Source labels for calcium flux units and volume need further semantic audit; no corrections applied.']},'conditions':{},'strength_duration':{}}
    fig,axes=plt.subplots(3,3,figsize=(13,9),layout='constrained')
    for row,kind in enumerate(MODELS):
        m=models[kind];names=[v.qname() for v in m.states()];signals=list(dict.fromkeys([T]+names+[v.qname() for v in m.variables(deep=True) if v.name().startswith('i_') and not v.is_constant() and not v.is_state()]+['cp42_input.pace']))
        conditions=[None,.825,.325] if kind=='N' else [None,1.,.825]
        for col,bcl in enumerate(conditions):
            print('Running',kind,bcl,flush=True);r,z=adapt(myokit,m,kind,bcl,signals,raw);report['conditions'][r['label']]=r;dump(out/'avn_4_2_summary.json',report)
            ax=axes[row,col];ax.plot(z[T],z[V],lw=.9);ax.set(title=r['label'],xlabel='Time (s)',ylabel='Vm (mV)');ax.grid(alpha=.2)
            print(r['label'],'convergence',r['convergence_screen'],'solver',r['solver']['screen_0p1mV'],'crossings',len(r['cross_s']),flush=True)
        if kind!='N':
            print('Strength-duration',kind,flush=True);report['strength_duration'][kind]=strength(myokit,m,report['conditions'][kind+'_free']['startup_state'],kind,signals);dump(out/'avn_4_2_summary.json',report)
    fig.savefig(out/'avn_4_2_voltage.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
    for k,rr in report['strength_duration'].items():
        rr=[r for r in rr if r['bracketed']];ax.plot([r['width_ms'] for r in rr],[r['upper_nA'] for r in rr],'-o',label=k)
    ax.set(xscale='log',yscale='log',xlabel='Pulse width (ms)',ylabel='Threshold magnitude (nA)');ax.grid(alpha=.3);ax.legend();fig.savefig(out/'avn_4_2_strength_duration.png',dpi=150);plt.close(fig)
    report['status']='COMPLETE_REVIEW_PENDING';dump(out/'avn_4_2_summary.json',report)
    shutil.copyfile(__file__,out/'run_checkpoint_4_2.py')
    files=[out/x for x in ('avn_4_2_summary.json','avn_4_2_voltage.png','avn_4_2_strength_duration.png','run_checkpoint_4_2.py')]
    dump(out/'review_manifest.json',{p.name:sha(p) for p in files});files.append(out/'review_manifest.json')
    archive=out.parent/(out.name+'_review.zip')
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in files:z.write(p,p.name)
    print('Send ONLY:',archive.resolve(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--previous',type=Path,default=Path('checkpoint_4_1_results'));p.add_argument('--out',type=Path,default=Path('checkpoint_4_2_results'));p.add_argument('--check-only',action='store_true');run(p.parse_args())
