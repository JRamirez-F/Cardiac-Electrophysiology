"""Checkpoint 2.2: Loewe-Lutz-Fabbri-Severi dynamic-ion human SAN. Use author repository revision 815dfdbcef94. Source unchanged; ACh singularity regularized in memory.
Run: python run_checkpoint_2_2.py LoeweLutzFabbriSeveri_2021_revision.cellml
Native time is seconds; plots/metrics explicitly use ms. No pacing protocol.
"""
import argparse, csv, hashlib, json, platform
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import myokit
import myokit.formats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SOURCE='https://models.physiomeproject.org/workspace/58f/rawfile/815dfdbcef947799f6745faf37daeaa362db9c10/LoeweLutzFabbriSeveri.cellml'
PAPER='https://doi.org/10.1016/j.bpj.2019.07.037'
REPRO=None

def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def metrics(t,v,ca,dv):
    # local maxima above zero, separated by 200 ms; retain strongest if adjacent
    cand=np.flatnonzero((v[1:-1]>v[:-2])&(v[1:-1]>=v[2:])&(v[1:-1]>0))+1
    peaks=[]
    for i in cand:
        if peaks and t[i]-t[peaks[-1]]<200:
            if v[i]>v[peaks[-1]]: peaks[-1]=int(i)
        else: peaks.append(int(i))
    rows=[]; cycles=[]
    for j in range(1,len(peaks)-1):
        p0,p,p1=peaks[j-1:j+2]
        lo=p0+int(np.argmin(v[p0:p+1])); hi=p+int(np.argmin(v[p:p1+1]))
        if hi<=p or lo>=p: continue
        act=lo+int(np.argmax(dv[lo:p+1])); mdp=float(v[lo]); peak=float(v[p]); amp=peak-mdp
        def crossing(percent):
            level=peak-percent/100*amp
            k=np.flatnonzero((v[p:hi]>=level)&(v[p+1:hi+1]<level))
            if not len(k): return None
            k=p+int(k[0]); return float(t[k]+(level-v[k])*(t[k+1]-t[k])/(v[k+1]-v[k])-t[act])
        sl=slice(lo,hi+1); ca0=float(np.min(ca[sl])); ca1=float(np.max(ca[sl]));
        ddr=float((np.interp(t[lo]+100,t,v)-mdp)*10) if t[lo]+100<t[p] else None
        rows.append({'cycle_length_ms':float(t[p]-t[p0]),'rate_bpm':float(60000/(t[p]-t[p0])),'MDP_mV':mdp,'peak_mV':peak,'amplitude_mV':amp,'max_dVdt_V_per_s':float(dv[act]),'APD20_ms':crossing(20),'APD50_ms':crossing(50),'APD90_ms':crossing(90),'DDR100_mV_per_s':ddr,'Ca_min_nM':ca0,'Ca_max_nM':ca1,'Ca_amplitude_nM':ca1-ca0,'peak_time_ms':float(t[p]),'MDP_time_ms':float(t[lo])})
        cycles.append((lo,hi))
    return rows,cycles

def regularize_ach_gate(model):
    """Remove the ACh=0 singularity, preserving the original units and coefficients.

    A/(1 + K/x) + B -> (A*x)/(x+K) + B, x=(ACh/1 mM)^n.
    Refuse any unexpected equation structure rather than patch another model.
    """
    alpha = model.get('i_KACh_a_gate.alpha_a')
    ach = model.get('Rate_modulation_experiments.ACh')
    old = alpha.rhs()
    def require(condition):
        if not condition:
            raise ValueError('Unexpected alpha_a equation; no regularization applied: ' + old.code())
    require(isinstance(old, myokit.Plus))
    fraction, offset = old[0], old[1]
    require(isinstance(fraction, myokit.Divide))
    numerator, denominator = fraction[0], fraction[1]
    require(isinstance(denominator, myokit.Plus))
    one, inner = denominator[0], denominator[1]
    require(isinstance(inner, myokit.Divide))
    k, x = inner[0], inner[1]
    require(isinstance(x, myokit.Power))
    require(myokit.Name(ach) in x.references())
    require(abs(one.eval()-1)<1e-14 and abs(k.eval()-1.2155e-6)<1e-14)
    require(abs(x[1].eval()-1.6951)<1e-14 and abs(offset.eval()-0.025641)<1e-14)
    require(abs(numerator.eval()-(3.5988-0.025641))<1e-12)
    new = myokit.Plus(myokit.Divide(myokit.Multiply(numerator,x),myokit.Plus(x,k)),offset)
    # Check the actual imported expressions at positive ACh, restoring the exact
    # original ACh RHS before integration. Never simulate with altered ACh here.
    original_ach = ach.rhs()
    checks = []
    try:
        for c in (1e-9,1e-6,1e-5,1e-4,1e-3,1e-2):
            ach.set_rhs(myokit.Number(c,ach.unit()))
            a,b = float(old.eval()),float(new.eval())
            if not np.isclose(a,b,rtol=1e-12,atol=1e-14):
                raise ValueError('ACh regularization equivalence check failed.')
            checks.append({'ACh_mM':c,'original_per_s':a,'regularized_per_s':b})
        ach.set_rhs(myokit.Number(0,ach.unit()))
        zero = float(new.eval())
        if not np.isclose(zero,0.025641,rtol=0,atol=1e-14):
            raise ValueError('Incorrect ACh=0 limit.')
    finally:
        ach.set_rhs(original_ach)
    alpha.set_rhs(new)
    model.validate()
    return {'variable':alpha.qname(),'original_rhs':old.code(),'regularized_rhs':new.code(),
            'reason':'Removable singularity at ACh=0; algebraically equivalent for ACh>0',
            'zero_limit_per_s':zero,'positive_ACh_equivalence_checks':checks,
            'source_CellML_modified':False,'kinetic_coefficients_modified':False}

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('cellml',type=Path);ap.add_argument('--out',type=Path,default=Path('checkpoint_2_2_results'));a=ap.parse_args()
    if a.out.exists(): raise FileExistsError(f'{a.out} exists. Use --out for a new run.')
    raw=a.cellml.read_bytes(); sha=hashlib.sha256(raw).hexdigest()
    # Reject malformed MathML and unexpected revisions before Myokit import.
    root=ET.fromstring(raw)
    ns={'c':'http://www.cellml.org/cellml/1.0#','m':'http://www.w3.org/1998/Math/MathML'}
    M='{'+ns['m']+'}'
    if root.get('name')!='Loewe_Lutz_Fabbri_Severi_human_sinus_node_model':
        raise ValueError('Expected the Loewe dynamic-ion CellML model.')
    bad=[x for x in root.iter(M+'apply') if len(x) and x[0].tag==M+'divide' and len(x)!=3]
    if bad: raise ValueError('Malformed MathML division: download the author revision at '+SOURCE)
    gate=root.find("c:component[@name='i_CaL_fL_gate']",ns)
    eqs=[x for x in gate.findall('m:math/m:apply',ns) if len(x)==3 and x[1].tag==M+'ci' and x[1].text.strip()=='fL_infinity']
    if len(eqs)!=1: raise ValueError('Unexpected fL_infinity expression.')
    divisions=[x for x in eqs[0].iter(M+'apply') if len(x) and x[0].tag==M+'divide']
    if not any(len(x)==3 and x[2].tag==M+'apply' and x[2][0].tag==M+'plus' and {y.text.strip() for y in x[2] if y.tag==M+'ci'}=={'k_fL'} and any(y.tag==M+'cn' and float(y.text)==5.3 for y in x[2]) for x in divisions):
        raise ValueError('Expected the published 5.3 + k_fL denominator in fL_infinity.')
    m=myokit.formats.importer('cellml').model(str(a.cellml));m.validate();a.out.mkdir(parents=True)
    (a.out/'imported_model.txt').write_text(m.code(),encoding='utf-8')
    vs=list(m.variables(deep=True)); states=list(m.states()); time=m.time()
    def pick(name,required=True):
        matches=[v for v in vs if v.qname().lower()==name.lower()]
        if len(matches)==1:return matches[0]
        if required:raise ValueError(f'Missing or ambiguous mapping: {name}; inspect imported_model.txt.')
        return None
    voltage=pick('Membrane.V_ode'); ca=pick('Ca_dynamics.Cai');
    if not voltage.is_state() or not ca.is_state():raise ValueError('Expected dynamic voltage and cytosolic calcium.')
    for var,u in [(time,'s'),(voltage,'mV'),(ca,'mM')]:
        if var.unit()!=myokit.parse_unit(u):raise ValueError(f'Unexpected unit for {var.qname()}: {var.unit()} (expected {u})')
    # Verify default conditions; do not silently alter source mathematics or constants.
    flags={}
    for n in ['Membrane.clamp_mode','Rate_modulation_experiments.ACh','Rate_modulation_experiments.Iso_1_uM','Nai_concentration.Nai_clamp']:
        v=pick(n,False)
        if v is not None:flags[n]=float(v.eval())
    for n in ['Rate_modulation_experiments.ACh','Rate_modulation_experiments.Iso_1_uM']:
        if n not in flags or flags[n]!=0:raise ValueError(f'Cannot establish unmodulated spontaneous control: {n}={flags.get(n)}')
    if flags.get('Membrane.clamp_mode',0)!=0: raise ValueError('Voltage clamp active.')
    nai,ki=pick('Nai_concentration.Nai'),pick('Ki_concentration.Ki')
    if not (nai.is_state() and ki.is_state()) or len(states)!=35: raise ValueError('Expected 35 states including dynamic Na and K.')
    if m.binding('pace') is not None:raise ValueError('Unexpected pacing binding in autonomous model.')
    patch=regularize_ach_gate(m)
    dump(a.out/'numerical_regularization.json',patch)
    (a.out/'regularized_model.txt').write_text(m.code(),encoding='utf-8')
    print('ACh gate regularized: positive-ACh equivalence checks passed; alpha_a(0) =',patch['zero_limit_per_s'], '1/s',flush=True)
    initial=m.initial_values(as_floats=True)
    with (a.out/'variable_registry.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['qname','unit','state','initial_value','rhs','constant_value','binding'])
        for v in vs:
            w.writerow([v.qname(),str(v.unit()),v.is_state(),initial[states.index(v)] if v.is_state() else '',v.rhs().code(),float(v.eval()) if v.is_constant() else '',v.binding() or ''])
    currents=[]; missing=[]
    for n in ['i_f.i_f','i_f.i_fNa','i_f.i_fK','i_Na.i_Na','i_CaL.i_CaL','i_CaL.i_siCa','i_CaT.i_CaT','i_Kr.i_Kr','i_Ks.i_Ks','i_to.i_to','i_Kur.i_Kur','i_NaCa.i_NaCa','i_NaK.i_NaK','i_KACh.i_KACh','i_SK.i_SK','Membrane.i_tot','Ca_SR_release.j_SRCarel','Ca_intracellular_fluxes.j_up','Ca_intracellular_fluxes.j_tr']:
        v=pick(n,False)
        (currents if v is not None else missing).append(v.qname() if v is not None else n)
    tname,vname,cname=time.qname(),voltage.qname(),ca.qname();dname='dot('+vname+')'
    sig=list(dict.fromkeys([tname,vname,cname,dname]+[v.qname() for v in states]+currents))
    sim=myokit.Simulation(m,None);sim.set_tolerance(abs_tol=1e-9,rel_tol=1e-8);sim.set_max_step_size(.001)
    reports={}; previous=0
    def collect(s,dt):
        log=s.run(6,log=sig,log_interval=dt).npview(); arrays={k:np.asarray(log[k],dtype=float) for k in sig}
        if not all(np.isfinite(x).all() for x in arrays.values()):raise ValueError('Nonfinite logged result.')
        t=(arrays[tname]-arrays[tname][0])*1000;v=arrays[vname];c=arrays[cname]*1e6;dv=arrays[dname]/1000 # mV/s -> V/s
        r,cycles=metrics(t,v,c,dv)
        for x in (nai,ki,ca,pick('Ca_dynamics.Ca_sub'),pick('Ca_dynamics.Ca_nsr'),pick('Ca_dynamics.Ca_jsr')):
            if np.min(arrays[x.qname()])<=0: raise ValueError('Nonpositive concentration '+x.qname())
        # Exact phase to first order by interpolating ascending -40 mV crossings.
        crossings=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40))
        phase=[]
        for i in crossings:
            frac=(-40-v[i])/(v[i+1]-v[i])
            phase.append({x.qname():float(arrays[x.qname()][i]+frac*(arrays[x.qname()][i+1]-arrays[x.qname()][i])) for x in states})
        phase_delta={k:phase[-1][k]-phase[-2][k] for k in phase[-1]} if len(phase)>=2 else {}
        extra={'ascending_minus40mV_phase_delta_last_two':phase_delta,'phase_crossings':len(phase),'ion_ranges_mM':{x.qname():[float(np.min(arrays[x.qname()])),float(np.max(arrays[x.qname()]))] for x in (nai,ki,ca,pick('Ca_dynamics.Ca_sub'),pick('Ca_dynamics.Ca_nsr'),pick('Ca_dynamics.Ca_jsr'))}}
        delta={}
        if len(cycles)>=2:
            # Same phase (MDP), sampled state difference; phase sampling uncertainty is explicit.
            p,q=cycles[-2][0],cycles[-1][0]
            delta={x.qname():float(arrays[x.qname()][q]-arrays[x.qname()][p]) for x in states}
        return arrays,r,delta,extra
    for stop in (100,300):
        print(f'Autonomous conditioning to {stop} s (no stimuli)...',flush=True)
        sim.run(stop-previous,log=myokit.LOG_NONE); previous=stop
        saved=sim.state();t0=sim.time(); arr,rows,delta,extra=collect(sim,.0001)
        reports[str(stop)]={'complete_cycles':rows,'phase_and_ion_audit':extra,'sampled_MDP_phase_state_delta_last_two':delta,'state_at_conditioning_boundary':dict(zip([v.qname() for v in states],map(float,saved)))}
        sim.set_state(saved);sim.set_time(t0)
        print('Last complete cycle:',rows[-1] if rows else 'NO COMPLETE AP',flush=True)
    fine=myokit.Simulation(m,None);fine.set_state(saved);fine.set_time(t0);fine.set_tolerance(abs_tol=1e-11,rel_tol=1e-10);fine.set_max_step_size(.0001)
    farr,frows,fdelta,fextra=collect(fine,.00005)
    if len(arr[tname])*2!=len(farr[tname]) or not np.allclose(arr[tname],farr[tname][::2],atol=1e-9,rtol=0):raise ValueError('Common time grid mismatch.')
    diffs={'voltage_max_mV':float(np.max(np.abs(arr[vname]-farr[vname][::2]))),'calcium_max_nM':float(np.max(np.abs(arr[cname]-farr[cname][::2]))*1e6)}
    np.savez_compressed(a.out/'refined_signals.npz',**farr)
    dump(a.out/'state_after_300s.json',dict(zip([v.qname() for v in states],map(float,saved))))
    summary={'status':'SAN_BASELINE_CANDIDATE_NOT_VALIDATED','script_version':'2.2.0','source_file':a.cellml.name,'source_sha256':sha,'source_identity_not_independently_verified':True,'numerical_regularization':patch,'intended_source':SOURCE,'paper':PAPER,'reproducibility_study':REPRO,'fL_infinity_verified_denominator':'5.3 mV + k_fL','initial_voltage_as_supplied_mV':float(initial[states.index(voltage)]),'python':platform.python_version(),'myokit':myokit.__version__,'numpy':np.__version__,'time_unit':'s','voltage_unit':'mV','calcium_unit':'mM','state_count':len(states),'flags':flags,'stimuli':None,'conditioning_seconds':[100,300],'standard_solver':{'atol':1e-9,'rtol':1e-8,'max_step_s':.001,'log_interval_s':.0001},'refined_solver':{'atol':1e-11,'rtol':1e-10,'max_step_s':.0001,'log_interval_s':.00005},'checkpoints':reports,'refined_cycles':frows,'refined_phase_and_ion_audit':fextra,'refined_MDP_phase_state_delta':fdelta,'common_grid_discrepancies':diffs,'current_and_flux_variables':{n:str(m.get(n).unit()) for n in currents},'unmapped_optional_signals':missing,'metric_definitions':{'CL':'peak to peak','MDP':'minimum between adjacent peaks','activation':'max equation dV/dt between MDP and peak','APD':'activation to percentage repolarization from peak relative to preceding MDP','DDR100':'mean slope during 100 ms following MDP','Ca':'minimum and maximum between consecutive MDPs','phase_state_delta':'sampled MDP, not exact Poincare crossing'}}
    dump(a.out/'san_summary.json',summary)
    tt=(farr[tname]-farr[tname][0])*1000
    groups=[([vname],'Vm (mV)',1),([cname],'Cytosolic Ca (nM)',1e6)]
    for names,label in [(['i_f.i_f','i_CaL.i_CaL','i_CaT.i_CaT','i_Na.i_Na'],'Inward channel currents'),(['i_Kr.i_Kr','i_Ks.i_Ks','i_to.i_to','i_Kur.i_Kur','i_SK.i_SK'],'K currents'),(['i_NaCa.i_NaCa','i_NaK.i_NaK'],'Transport currents')]:
        names=[x.qname() for n in names if (x:=pick(n,False)) is not None]
        if names:groups.append((names,label+' (native units)',1))
    groups.extend([([nai.qname()],'Intracellular Na (mM)',1),([ki.qname()],'Intracellular K (mM)',1)])
    fig,axes=plt.subplots(len(groups),1,figsize=(12,2.6*len(groups)),sharex=True)
    for ax,(names,label,scale) in zip(axes,groups):
        for n in names:ax.plot(tt,farr[n]*scale,label=n,linewidth=1.1)
        ax.set_ylabel(label);ax.grid(alpha=.2)
        if len(names)>1:ax.legend(loc='upper right',fontsize=8)
    axes[-1].set_xlabel('Time after conditioning (ms)');fig.suptitle('Loewe SAN | dynamic-ion spontaneous baseline | candidate');fig.tight_layout();fig.savefig(a.out/'san_baseline.png',dpi=150);plt.close(fig)
    print('Refined last cycle:',frows[-1] if frows else 'NO COMPLETE AP');print('Common grid discrepancies:',diffs);print('Outputs:',a.out.resolve())
if __name__=='__main__':main()
