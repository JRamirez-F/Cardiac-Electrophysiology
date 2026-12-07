"""2.6a: audit and reconcile SAN ion-current bookkeeping before signaling transfer.
Requires the exact Loewe CellML revision, 2.2b results and existing helper scripts.
Creates a NEW diagnostic derivative; does not edit either published source.
Native time seconds, ACh mM, legacy ISO binary (0 or 1), currents nA.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import myokit, myokit.formats
from run_checkpoint_2_2 import regularize_ach_gate, metrics, dump, plt
from run_checkpoint_2_2b import SHA, replace_fl, replace_sk, IONS, RYR, V, CA

ACH='Rate_modulation_experiments.ACh'
ISO='Rate_modulation_experiments.Iso_1_uM'
CAL='i_CaL.i_CaL'
PARTS=['i_CaL.i_siCa','i_CaL.i_siK','i_CaL.i_siNa']
KSTATE='Ki_concentration.Ki'
KACH='i_KACh.i_KACh'
SK='i_SK.i_SK'
ITOT='Membrane.i_tot'
OTHER=['i_Na.i_Na','i_f.i_fNa','i_f.i_fK','i_Kur.i_Kur','i_to.i_to','i_Kr.i_Kr','i_Ks.i_Ks',SK,'i_NaK.i_NaK','i_NaCa.i_NaCa','i_CaT.i_CaT']
CASES=[('control',0.,0.),('ACh_10nM',1e-5,0.),('ACh_100nM',1e-4,0.),('ISO_legacy_on',0.,1.),('combined',1e-4,1.)]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def refs(expr):return {r.var().qname() for r in expr.references()}
def patch_bookkeeping(m):
    changes=[]
    def name(n):return myokit.Name(m.get(n))
    k=m.get(KSTATE);old=k.rhs()
    expected={'i_Kur.i_Kur','i_to.i_to','i_Kr.i_Kr','i_Ks.i_Ks','i_f.i_fK','i_CaL.i_siK',SK,'i_NaK.i_NaK'}
    if KACH in refs(old) or not expected.issubset(refs(old)) or KACH not in refs(m.get(ITOT).rhs()):raise ValueError('Unexpected K balance')
    matches=[e for e in old.walk() if e==name(SK)]
    if len(matches)!=1:raise ValueError('Unexpected SK multiplicity')
    k.set_rhs(old.clone(subst={matches[0]:myokit.Plus(name(SK),name(KACH))}))
    changes.append({'variable':KSTATE,'old':old.code(),'new':k.rhs().code(),'reason':'Include the potassium-selective IKACh current in the intracellular K balance.'})
    total=m.get(CAL);old=total.rhs()
    sums=[e for e in old.walk() if isinstance(e,myokit.Plus) and refs(e)==set(PARTS)]
    if len(sums)!=1 or refs(old)!=set(PARTS+['i_CaL.ACh_block','i_CaL.Iso_increase']):raise ValueError('Unexpected ICaL total: '+old.code())
    summation=sums[0]
    # Verify the exact source factor structure; no guessed coefficients.
    expected_code='(i_CaL.i_siCa + i_CaL.i_siK + i_CaL.i_siNa) * (1 - i_CaL.ACh_block) * 1 * i_CaL.Iso_increase'
    if old.code()!=expected_code:raise ValueError('Unexpected ICaL expression: '+old.code())
    # Move the existing multiplier into each component, preserving total current
    # for any identical state/input. This also passes it to all species fluxes.
    for n in PARTS:
        var=m.get(n);before=var.rhs()
        var.set_rhs(old.clone(subst={summation:before}))
        changes.append({'variable':n,'old':before.code(),'new':var.rhs().code(),'reason':'Apply the original common modulation factor to this species current.'})
    total.set_rhs(summation.clone())
    changes.append({'variable':CAL,'old':old.code(),'new':total.rhs().code(),'reason':'Sum the already modulated species currents; no double scaling.'})
    m.validate();return changes

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cellml',type=Path);p.add_argument('--reconciliation',type=Path,default=Path('checkpoint_2_2b_results/reconciliation_summary.json'));p.add_argument('--out',type=Path,default=Path('checkpoint_2_6a_results'));p.add_argument('--check-only',action='store_true');a=p.parse_args()
    rec=json.loads(a.reconciliation.read_text(encoding='utf-8'))
    if sha(a.cellml)!=SHA or rec['source_sha256']!=SHA:raise ValueError('Use the exact 2021 revision from 2.2b')
    original=myokit.formats.importer('cellml').model(str(a.cellml));reg=regularize_ach_gate(original);table=[replace_fl(original),replace_sk(original)];original.validate()
    ref=rec['branches']['table_both'];saved=ref['state_after_conditioning'];names=[v.qname() for v in original.states()]
    if len(names)!=35 or set(saved)!=set(names) or table!=ref['diagnostic_changes']:raise ValueError('Candidate mismatch')
    if original.time().unit()!=myokit.parse_unit('s') or original.binding('pace') is not None:raise ValueError('Time or pacing mismatch')
    for n in (ACH,ISO):
        if not original.get(n).is_literal() or original.get(n).eval()!=0:raise ValueError('Unexpected input: '+n)
    initial=[saved[n] for n in names];original.set_initial_values(initial)
    corrected=original.clone();changes=patch_bookkeeping(corrected)
    # Inspect actual changed equations and preserve both complete definitions.
    models={'reference':original,'bookkeeping_candidate':corrected}
    for model in models.values():model.validate()
    tn=original.time().qname();dn='dot('+V+')'
    signals=list(dict.fromkeys([tn,V,dn]+IONS+RYR+[CAL,KACH,ITOT]+PARTS+OTHER))
    for model in models.values():
        for n in signals:
            if n!=dn and model.get(n).is_constant():raise ValueError('Unexpected constant signal '+n)
    def make(m,fine=False):
        s=myokit.Simulation(m,None);s.set_tolerance(abs_tol=1e-11 if fine else 1e-9,rel_tol=1e-10 if fine else 1e-8);s.set_max_step_size(.0001 if fine else .001);return s
    def switch(s,ach,iso):
        before=np.asarray(s.state());t=s.time();s.set_constant(ACH,ach);s.set_constant(ISO,iso)
        if not np.array_equal(before,s.state()) or s.time()!=t:raise ValueError('Intervention reset state or time')
    def record(s,seconds,dt=.0001):
        d=s.run(seconds,log=signals,log_interval=dt).npview();z={n:np.asarray(d[n],float) for n in signals}
        if not all(np.isfinite(x).all() for x in z.values()) or any(z[n].min()<=0 for n in IONS):raise ValueError('Nonfinite signal or nonpositive ion concentration')
        return z
    def summarize(z,label,duration):
        t=(z[tn]-z[tn][0])*1000;v=z[V];rows,_=metrics(t,v,z[CA]*1e6,z[dn]/1000)
        mean={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','rate_bpm','DDR100_mV_per_s') and all(r[k] is not None for r in rows)} if rows else {}
        if 'cycle_length_ms' in mean:mean['rate_bpm']=60000/mean['cycle_length_ms']
        raw=sum(z[n] for n in PARTS);cal_error=z[CAL]-raw
        # Reconstruct charge-equivalent transmembrane flux from the actual species
        # terms in the source Na/K/Ca equations. NCX and NaK stoichiometry cancel
        # to their net currents. This is NOT a full total-cell mass-balance proof.
        flux=sum(z[n] for n in OTHER)+raw
        if label=='bookkeeping_candidate':flux=flux+z[KACH]
        residual=z[ITOT]-flux
        ix=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));ry=sum(z[n] for n in RYR)
        return {'mean':mean,'complete_cycles':len(rows),'ascending_crossings':len(ix),'crossing_count_per_min':float(len(ix)*60/duration),'voltage_range_mV':[float(v.min()),float(v.max())],'ion_ranges_mM':{n:[float(z[n].min()),float(z[n].max())] for n in IONS},'ryr_sum_range':[float(ry.min()),float(ry.max())],'ICaL_component_residual_max_pA':float(np.max(abs(cal_error))*1000),'membrane_vs_species_current_residual_max_pA':float(np.max(abs(residual))*1000),'membrane_vs_species_current_residual_rms_pA':float(np.sqrt(np.mean(residual**2))*1000),'IKACh_peak_abs_pA':float(np.max(abs(z[KACH]))*1000)}
    sims={label:make(m) for label,m in models.items()}
    baseline={};raw={}
    for label,s in sims.items():
        z=record(s,12);raw[label]=z;baseline[label]=summarize(z,label,12)
        for k,lim in [('cycle_length_ms',.2),('APD90_ms',.2),('MDP_mV',.02),('Ca_amplitude_nM',.1)]:
            if abs(baseline[label]['mean'][k]-ref['refined']['mean'][k])>lim:raise ValueError('Baseline mismatch '+label+' '+k)
    baseline_diff={n:float(np.max(abs(raw['reference'][n]-raw['bookkeeping_candidate'][n]))) for n in (V,CA,CAL,ITOT)}
    if baseline_diff[V]>.03 or baseline_diff[CA]*1e6>.1:raise ValueError('Baseline traces diverged')
    # Verify all intervention input/recording paths before long conditioning.
    preflight={}
    for label,s in sims.items():
        preflight[label]={}
        for case,ach,iso in CASES:
            s.set_state(initial);s.set_time(0);switch(s,ach,iso);z=record(s,2);q=summarize(z,label,2);preflight[label][case]=q
            if label=='bookkeeping_candidate' and max(q['ICaL_component_residual_max_pA'],q['membrane_vs_species_current_residual_max_pA'])>1e-6:raise ValueError('Current balance preflight failed '+case)
            switch(s,0,0);record(s,2)
    print('Baseline, both model builds and all intervention preflights passed.',flush=True)
    if a.check_only:return
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True)
    for label,m in models.items():(a.out/(label+'.mmt')).write_text(m.code(),encoding='utf-8')
    report={'status':'DIAGNOSTIC_DERIVATIVE_NOT_PRODUCTION','source_sha256':SHA,'reconciliation_sha256':sha(a.reconciliation),'table_changes':table,'regularization':reg,'bookkeeping_changes':changes,'baseline':baseline,'baseline_trace_discrepancies_native_units':baseline_diff,'preflight':preflight,'protocol':{'exposure_s':300,'recovery_s':300,'acute_window_s':12,'late_window_s':20,'ISO':'legacy binary switch, not graded Linder signaling','ACh':'native mM','no_state_resets_within_branch':True,'solver':{'atol':1e-9,'rtol':1e-8,'max_step_s':.001}},'branches':{}}
    traces={}
    for label,s in sims.items():
        report['branches'][label]={}
        for case,ach,iso in CASES:
            print(label,case,flush=True);s.set_state(initial);s.set_time(0);switch(s,ach,iso)
            r={'ACh_mM':ach,'ISO_binary':iso};report['branches'][label][case]=r
            try:
                z=record(s,12);r['acute']=summarize(z,label,12);s.run(268,log=myokit.LOG_NONE);z=record(s,20);r['adapted']=summarize(z,label,20)
                traces[label,case]={n:z[n][::5].copy() for n in (tn,V,CA,ITOT,CAL,KACH,*PARTS)}
                if label=='bookkeeping_candidate':
                    r['adapted_balance_pass']=max(r['adapted']['ICaL_component_residual_max_pA'],r['adapted']['membrane_vs_species_current_residual_max_pA'])<=1e-6
                r['exposure_end_state']=dict(zip(names,map(float,s.state())))
                switch(s,0,0);z=record(s,12);r['acute_recovery']=summarize(z,label,12);s.run(268,log=myokit.LOG_NONE);z=record(s,20);r['late_recovery']=summarize(z,label,20);r['recovery_end_state']=dict(zip(names,map(float,s.state())));r['status']='completed'
            except Exception as e:
                r.update(status='failed_or_invalid',error=str(e));print(str(e),flush=True)
            dump(a.out/'bookkeeping_summary.json',report)
    fig,ax=plt.subplots(3,len(CASES),figsize=(17,8),sharex='col')
    for j,(case,_,_) in enumerate(CASES):
        for label in models:
            if (label,case) not in traces:continue
            z=traces[label,case];t=z[tn]-z[tn][0];sel=t<=6
            for i,y in enumerate([z[V],z[CA]*1e6,(z[CAL]-sum(z[n] for n in PARTS))*1000]):ax[i,j].plot(t[sel],y[sel],label=label,lw=1)
        ax[0,j].set_title(case);ax[2,j].set_xlabel('Late exposure (s)')
    for i,y in enumerate(['Vm (mV)','Cytosolic Ca (nM)','ICaL component mismatch (pA)']):ax[i,0].set_ylabel(y)
    ax[0,0].legend(fontsize=7);fig.tight_layout();fig.savefig(a.out/'bookkeeping_traces.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve())
if __name__=='__main__':main()
