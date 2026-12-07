"""2.6a follow-up: exercise nonzero IKACh and dissect legacy ISO effects.
Requires the bookkeeping_candidate.mmt and bookkeeping_summary.json from 2.6a.
All modified models are diagnostic derivatives, never overwrite sources.
Native units: time s, ACh mM, currents nA, voltage mV, concentrations mM.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import myokit
from run_checkpoint_2_2 import metrics, dump, plt
from run_checkpoint_2_6a import ACH, ISO, CAL, PARTS, KSTATE, KACH, ITOT, OTHER, IONS, RYR, V, CA

ENABLE='i_KACh.ACh_on'
GROUPS={
    'If':['i_f_y_gate.Iso_shift'],
    'ICaL':['i_CaL.Iso_increase','i_CaL_dL_gate.Iso_shift_dL','i_CaL_dL_gate.Iso_slope_dL'],
    'IKs':['i_Ks.g_Ks','i_Ks_n_gate.Iso_shift'],
    'NaK':['i_NaK.Iso_increase'],
    'SERCA':['Ca_intracellular_fluxes.b_up'],
}
ALL=set(GROUPS)

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def names(expr):return {r.var().qname() for r in expr.references()}
def make(m,fine=False):
    s=myokit.Simulation(m,None)
    s.set_tolerance(abs_tol=1e-11 if fine else 1e-9,rel_tol=1e-10 if fine else 1e-8)
    s.set_max_step_size(.0001 if fine else .001)
    return s

def set_inputs(s,ach,iso):
    x=np.asarray(s.state()); t=s.time()
    s.set_constant(ACH,ach);s.set_constant(ISO,iso)
    if not np.array_equal(x,s.state()) or s.time()!=t:raise ValueError('Unexpected state/time reset')

def build(base,enabled,groups):
    m=base.clone();v=m.get(ENABLE);v.set_rhs(myokit.Number(float(enabled),v.unit()))
    changes=[]
    # Set ISO=0 in the RHS of only the omitted legacy targets. This preserves
    # ACh-dependent SERCA regulation, and leaves all other parameters untouched.
    for group,variables in GROUPS.items():
        if group in groups:continue
        for n in variables:
            v=m.get(n);old=v.rhs();iso=m.get(ISO)
            v.set_rhs(old.clone(subst={myokit.Name(iso):myokit.Number(0,iso.unit())}))
            changes.append({'variable':n,'old':old.code(),'new':v.rhs().code()})
    m.validate();return m,changes

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--previous',type=Path,default=Path('checkpoint_2_6a_results'))
    p.add_argument('--out',type=Path,default=Path('checkpoint_2_6a_followup_results'))
    p.add_argument('--check-only',action='store_true');a=p.parse_args()
    mp=a.previous/'bookkeeping_candidate.mmt';jp=a.previous/'bookkeeping_summary.json'
    report0=json.loads(jp.read_text(encoding='utf-8'));base=myokit.load_model(str(mp));base.validate()
    if report0['source_sha256']!='7e372f1b04e53f0ec0bb34a1e6087c40907ff47009e2d8e436452bc583f11781':raise ValueError('Wrong source revision')
    for patch in report0['table_changes']+report0['bookkeeping_changes']:
        if base.get(patch['variable']).rhs().code()!=patch['new']:raise ValueError('Mismatch: '+patch['variable'])
    if base.get(ENABLE).eval()!=0 or base.get(ACH).eval()!=0 or base.get(ISO).eval()!=0:raise ValueError('Unexpected initial autonomic configuration')
    actual={v.qname() for v in base.variables(deep=True) if ISO in names(v.rhs())}
    expected={n for group in GROUPS.values() for n in group}
    if actual!=expected:raise ValueError('Unexpected ISO dependencies: '+str(actual^expected))
    states=[v.qname() for v in base.states()];initial=list(base.initial_values(as_floats=True))
    if len(states)!=35 or base.time().unit()!=myokit.parse_unit('s'):raise ValueError('Unexpected model dimensions or time')
    tn=base.time().qname();dn='dot('+V+')';dk='dot('+KSTATE+')'
    signals=list(dict.fromkeys([tn,V,dn,dk]+IONS+RYR+[CAL,KACH,ITOT]+PARTS+OTHER+['i_KACh_a_gate.a']))
    def record(s,duration,dt=.0001):
        d=s.run(duration,log=signals,log_interval=dt).npview();z={n:np.asarray(d[n],float) for n in signals}
        if not all(np.isfinite(x).all() for x in z.values()) or any(z[n].min()<=0 for n in IONS):raise ValueError('Invalid recorded state')
        return z
    def summarize(z):
        t=(z[tn]-z[tn][0])*1000;v=z[V];rows,_=metrics(t,v,z[CA]*1e6,z[dn]/1000)
        mean={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','rate_bpm','DDR100_mV_per_s') and all(r[k] is not None for r in rows)} if rows else {}
        if 'cycle_length_ms' in mean:mean['rate_bpm']=60000/mean['cycle_length_ms']
        cross=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));phase={}
        if len(cross)>=2:
            i=cross[-2:];f=(-40-v[i])/(v[i+1]-v[i]);tt=z[tn][i]+f*(z[tn][i+1]-z[tn][i])
            for n in IONS:
                x=z[n][i]+f*(z[n][i+1]-z[n][i]);phase[n]=float((x[1]-x[0])/(tt[1]-tt[0])*1000)
        residual=z[ITOT]-(sum(z[n] for n in OTHER+PARTS)+z[KACH]);ry=sum(z[n] for n in RYR)
        return {'mean':mean,'complete_cycles':len(rows),'ascending_crossings':len(cross),'Vm_range_mV':[float(v.min()),float(v.max())], 'ion_ranges_mM':{n:[float(z[n].min()),float(z[n].max())] for n in IONS},'phase_matched_drift_uM_per_s':phase,'IKACh_peak_abs_pA':float(np.max(abs(z[KACH]))*1000),'ICaL_residual_pA':float(np.max(abs(z[CAL]-sum(z[n] for n in PARTS)))*1000),'species_current_residual_pA':float(np.max(abs(residual))*1000),'RyR_sum_range':[float(ry.min()),float(ry.max())]}
    cases=[('control_GIRK_off',0,0.,0.,ALL),('control_GIRK_on',1,0.,0.,ALL),('ACh10_off',0,1e-5,0.,ALL),('ACh10_on',1,1e-5,0.,ALL),('ACh100_off',0,1e-4,0.,ALL),('ACh100_on',1,1e-4,0.,ALL),('ISO_all',1,0.,1.,ALL)]
    cases += [('ISO_'+g+'_only',1,0.,1.,{g}) for g in GROUPS]
    cases += [('ISO_without_ICaL',1,0.,1.,ALL-{'ICaL'})]
    # 13 independent branches; no resetting inside intervention/recovery.
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True)
    report={'status':'DIAGNOSTIC_ONLY','candidate_sha256':digest(mp),'previous_summary_sha256':digest(jp),'protocol':{'exposure_s':100,'recovery_s':300,'observation_s':12,'ISO':'binary target isolation, not graded dose','GIRK_enabled_is_exploratory':True},'preflight':{},'branches':{}}
    # Verify nonzero GIRK contribution directly at the same state and input.
    on,_=build(base,1,ALL);s=make(on);s.set_state(initial);set_inputs(s,1e-4,0.);s.run(2,log=myokit.LOG_NONE);x=s.state()
    omitted=on.clone();patch=next(p for p in report0['bookkeeping_changes'] if p['variable']==KSTATE)
    omitted.get(KSTATE).set_rhs(patch['old']);omitted.validate()
    zz=[]
    for m in (on,omitted):
        q=make(m);q.set_state(x);set_inputs(q,1e-4,0.);zz.append(record(q,.001))
    current=float(zz[0][KACH][0]);observed=float(zz[0][dk][0]-zz[1][dk][0]);den=(base.get('Cell_parameters.V_i').eval()+base.get('Cell_parameters.V_sub').eval())*base.get('Membrane.F').eval();predicted=-current/den
    report['GIRK_same_state_test']={'current_pA':current*1000,'observed_delta_dKi_mM_per_s':observed,'predicted_delta_dKi_mM_per_s':predicted,'absolute_error':abs(observed-predicted),'Vm_derivative_difference':float(zz[0][dn][0]-zz[1][dn][0])}
    if abs(current)<1e-8 or not np.isclose(observed,predicted,atol=1e-9,rtol=1e-7) or abs(zz[0][dn][0]-zz[1][dn][0])>1e-8:raise ValueError('GIRK derivative audit failed: '+str(report['GIRK_same_state_test']))
    # Baseline regression with GIRK off and on, at zero ACh.
    control=[]
    for enabled in (0,1):
        m,_=build(base,enabled,ALL);s=make(m);s.set_state(initial);set_inputs(s,0.,0.);z=record(s,12);q=summarize(z);control.append(z)
        for k,lim in [('cycle_length_ms',.2),('APD90_ms',.2),('MDP_mV',.02),('Ca_amplitude_nM',.1)]:
            if abs(q['mean'][k]-report0['baseline']['bookkeeping_candidate']['mean'][k])>lim:raise ValueError('Baseline regression failed '+k)
    report['zero_ACh_GIRK_toggle_trace_error']={'Vm_mV':float(np.max(abs(control[0][V]-control[1][V]))),'Ca_nM':float(np.max(abs(control[0][CA]-control[1][CA]))*1e6)}
    # Compile and record every distinct intervention before lengthy runs.
    for label,enable,ach,iso,groups in cases:
        print('Preflight',label,flush=True);m,changes=build(base,enable,groups);s=make(m);s.set_state(initial);set_inputs(s,ach,iso);z=record(s,2);q=summarize(z);report['preflight'][label]=q
        if max(q['ICaL_residual_pA'],q['species_current_residual_pA'])>1e-6:raise ValueError('Current balance failed: '+label)
        if enable and ach and q['IKACh_peak_abs_pA']<=1e-5:raise ValueError('GIRK remained silent: '+label)
        set_inputs(s,0.,0.);record(s,2)
    dump(a.out/'followup_summary.json',report)
    print('All recording preflights and nonzero GIRK derivative test passed.',flush=True)
    if a.check_only:return
    traces={}
    for label,enable,ach,iso,groups in cases:
        print('Running',label,flush=True);m,changes=build(base,enable,groups);s=make(m);s.set_state(initial);set_inputs(s,ach,iso)
        r={'GIRK_enabled':enable,'ACh_mM':ach,'ISO_binary':iso,'active_ISO_targets':sorted(groups),'equation_changes':changes};report['branches'][label]=r
        try:
            z=record(s,12);r['acute']=summarize(z);s.run(76,log=myokit.LOG_NONE);end=s.state();now=s.time();z=record(s,12);r['adapted']=summarize(z)
            traces[label]={n:z[n][::5].copy() for n in [tn,V,CA,KACH,KSTATE]};r['exposure_end_state']=dict(zip(states,map(float,s.state())))
            if label in ('ACh100_on','ISO_all','ISO_ICaL_only','ISO_without_ICaL'):
                fine=make(m,True);fine.set_state(end);fine.set_time(now);set_inputs(fine,ach,iso);f=record(fine,12,.00005)
                if len(f[tn][::2])!=len(z[tn]) or not np.allclose(f[tn][::2],z[tn],atol=1e-9,rtol=0):raise ValueError('Grid mismatch')
                r['endpoint_replay_solver_error']={'Vm_mV':float(np.max(abs(f[V][::2]-z[V]))),'Ca_nM':float(np.max(abs(f[CA][::2]-z[CA]))*1e6)}
            set_inputs(s,0.,0.);r['acute_recovery']=summarize(record(s,12));s.run(276,log=myokit.LOG_NONE);r['late_recovery']=summarize(record(s,12));r['status']='completed'
        except Exception as e:r.update(status='failed_or_invalid',error=str(e));print(e,flush=True)
        dump(a.out/'followup_summary.json',report)
    fig,ax=plt.subplots(3,2,figsize=(14,9),sharex='col')
    for j,labels in enumerate(([x[0] for x in cases if x[0].startswith(('control','ACh'))],[x[0] for x in cases if x[0].startswith('ISO')])):
        for label in labels:
            if label not in traces:continue
            z=traces[label];t=z[tn]-z[tn][0];sel=t<=6
            for i,n,scale in [(0,V,1),(1,CA,1e6),(2,KACH if j==0 else KSTATE,1000 if j==0 else 1)]:ax[i,j].plot(t[sel],z[n][sel]*scale,label=label,lw=1)
        ax[0,j].legend(fontsize=7);ax[2,j].set_xlabel('Late exposure (s; phases not aligned)');ax[0,j].set_ylabel('Vm (mV)');ax[1,j].set_ylabel('Cytosolic Ca (nM)');ax[2,j].set_ylabel('IKACh (pA)' if j==0 else 'Ki (mM)')
    fig.tight_layout();fig.savefig(a.out/'followup_traces.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve())
if __name__=='__main__':main()
