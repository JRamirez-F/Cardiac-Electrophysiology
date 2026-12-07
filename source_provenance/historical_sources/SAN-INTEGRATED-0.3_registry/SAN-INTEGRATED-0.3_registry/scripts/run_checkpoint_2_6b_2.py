"""2.6b.2: diagnostic downstream coupling of Linder signaling to Loewe.
Uses the successful 2.6b.1 MMT and JSON, plus original Linder CellML.
Preserves Loewe ion-current bookkeeping, uses donor modulation shapes normalized
at the measured signal-only basal state (a NEW model assumption, not fitting).
No hidden resets during exposure or washout. All outputs are diagnostic.
"""
import argparse, csv, json, traceback
from pathlib import Path
import numpy as np
import myokit, myokit.formats
from run_checkpoint_2_6b_1 import (sha, read, choose, literal, set_initial, recorder,
    set_inputs, make, SIGNALS, NEW_ISO, NEW_ACH, MOD, SHA, repair_interfaces,
    merge_component_connections, repair_units, patch_alpha, dump, plt,
    ACH, ISO, ENABLE, CAL, PARTS, KACH, ITOT, OTHER, IONS, RYR, V, CA)

GROUPS=('If','CaL_perm','CaL_shift','IKs','NaK','RyR','SERCA','GIRK')
COMP='autonomic_coupling'
N=myokit.Name; Q=myokit.Number

def donor_load(path, out):
    if sha(path)!=SHA: raise ValueError('Unexpected Linder source hash')
    raw,_=repair_interfaces(path.read_bytes());raw,_=merge_component_connections(raw);raw,_=repair_units(raw)
    cp=out/'linder_import_repaired.cellml';cp.write_bytes(raw)
    d=myokit.formats.importer('cellml').model(str(cp));patch_alpha(d)
    for n,x in [(MOD+'ANS',1),(MOD+'ACh',0),(MOD+'Iso_1_uM',0),(NEW_ISO,0),(NEW_ACH,0),('PLBp.kPP1',23850)]:literal(d,n,x)
    d.validate();return d

def build(base, donor, basal, raw_mode=False):
    m=base.clone();c=m.add_component(COMP); audit=[]; transferred=[]
    # donor variables permitted to read live receiver state, plus the explicitly
    # transferred signaling outputs and the two nM agonist inputs.
    shared={NEW_ISO,NEW_ACH,'cAMP.cAMP','PKA.PKA','PLBp.PLBp','ATPi.ATPi',
            'Membrane.V','Ionic_values.E_K','i_KACh.g_KACh','i_KACh.ACh_on','i_KACh_a_gate.a'}
    copied={}; active=set()
    def copy(d):
        n=d.qname()
        if n in shared:
            v=m.get(n)
            if d.unit()!=v.unit():raise ValueError('Unit mismatch '+n)
            return N(v)
        if n in copied:return N(copied[n])
        if d.is_state() or d.binding():raise ValueError('Unexpected donor dependency '+n)
        if n in active:raise ValueError('Cyclic donor dependency '+n)
        active.add(n)
        v=c.add_variable('donor_'+n.replace('.','__'));v.set_unit(d.unit())
        subst={r:copy(r.var()) for r in d.rhs().references() if isinstance(r,myokit.Name)}
        if set(subst)!=set(d.rhs().references()):raise ValueError('Unexpected derivative dependency '+n)
        v.set_rhs(d.rhs().clone(subst=subst));active.remove(n);copied[n]=v
        transferred.append({'source':n,'destination':v.qname(),'unit':str(d.unit()),'source_rhs':d.rhs().code(),'new_rhs':v.rhs().code()})
        return N(v)
    switches={}
    for g in GROUPS:
        v=c.add_variable('enable_'+g);v.set_unit(myokit.units.dimensionless);v.set_rhs(0);switches[g]=v
    # Evaluate donor modifiers with the receiver's measured basal signaling
    # values, not the donor's own starting state. The frozen donor is used only
    # for this algebraic calculation; its dynamic equations are not changed.
    frozen=donor.clone()
    for n in ['cAMP.cAMP','PLBp.PLBp']:
        v=frozen.get(n);v.demote();literal(frozen,n,basal[n])
    def basal_value(n):return float(frozen.get(n).eval())
    def set_target(n, g, expr, source, norm=None):
        v=m.get(n);old=v.rhs();on=myokit.More(N(switches[g]),Q(0))
        v.set_rhs(myokit.If(on,expr,old.clone()))
        audit.append({'target':n,'group':g,'source':source,'normalization':norm,'old':old.code(),'new':v.rhs().code()})
    def delta(source):
        r=copy(donor.get(source));b=basal_value(source)
        return (r if raw_mode else myokit.Minus(r,Q(b,donor.get(source).unit()))),b
    def factor(source, offset=0):
        r=copy(donor.get(source));b=basal_value(source)+offset
        if offset:r=myokit.Plus(Q(offset),r)
        if b<=0:raise ValueError('Invalid basal multiplier '+source)
        return (r if raw_mode else myokit.Divide(r,Q(b,donor.get(source).unit()))),b
    # Shifts use same sign convention as the existing legacy-shift operands.
    for target,source,g in [('i_f_y_gate.Iso_shift','i_f_y_gate.ANS_shift_i_f_y_gate','If'),
        ('i_CaL_dL_gate.Iso_shift_dL','i_CaL_dL_gate.ANS_shift_i_CaL_dL_gate','CaL_shift'),
        ('i_Ks_n_gate.Iso_shift','i_Ks_n_gate.ANS_shift_i_Ks_n_gate','IKs')]:
        x,b=delta(source);set_target(target,g,x,source,{'subtract_basal':b if not raw_mode else 0})
    for target,source,g in [('i_CaL.Iso_increase','i_CaL.ANS_cond_i_CaL','CaL_perm'),('i_NaK.Iso_increase','i_NaK.ANS_cond_i_NaK','NaK')]:
        x,b=factor(source,1);set_target(target,g,x,source,{'divide_basal_1_plus':b if not raw_mode else 1})
    source='i_Ks.ANS_cond_i_Ks';x,b=factor(source,1)
    set_target('i_Ks.g_Ks','IKs',myokit.Multiply(N(m.get('i_Ks.g_Ks_')),x),source,{'divide_basal_1_plus':b if not raw_mode else 1})
    source='Ca_SR_release.koCa';r=copy(donor.get(source));b=basal_value(source);v=m.get(source)
    x=r if raw_mode else myokit.Multiply(v.rhs().clone(),myokit.Divide(r,Q(b,v.unit())))
    set_target(source,'RyR',x,source,{'divide_donor_basal':b if not raw_mode else None})
    source='Ca_intracellular_fluxes.F_PLBp';r=copy(donor.get(source));b=basal_value(source)
    x=myokit.Multiply(Q(.9),r) if raw_mode else myokit.Divide(r,Q(b,donor.get(source).unit()))
    v=m.get('Ca_intracellular_fluxes.j_up');set_target(v.qname(),'SERCA',myokit.Multiply(v.rhs().clone(),x),source,{'divide_basal':b if not raw_mode else None,'raw_donor_factor':.9})
    # Direct muscarinic GIRK branch: donor current and BOTH kinetic rates.
    # The legacy inputs stay zero, and the existing K balance reads this current.
    for n in ['i_KACh_a_gate.alpha_a','i_KACh_a_gate.beta_a',KACH]:
        x=copy(donor.get(n));set_target(n,'GIRK',x,n,None)
    m.validate()
    if len(list(m.states()))!=37:raise ValueError('State count changed')
    for n in [CAL,*PARTS,ITOT,'Ki_concentration.Ki','Nai_concentration.Nai',CA]:
        if m.get(n).rhs().code()!=base.get(n).rhs().code():raise ValueError('Bookkeeping RHS changed '+n)
    for n in [ACH,ISO]:
        if m.get(n).eval()!=0:raise ValueError('Legacy inputs not zero')
    return m,audit,transferred,[v.qname() for v in copied.values() if not v.is_constant()]

def configure(s,groups):
    before=np.asarray(s.state());t=s.time()
    for g in GROUPS:s.set_constant(COMP+'.enable_'+g,int(g in groups))
    if not np.array_equal(before,s.state()) or t!=s.time():raise ValueError('Group switch reset state/time')

def phase_stats(m,z,q):
    t=z[m.time().qname()];v=z[V];i=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40))
    q['IKACh_peak_abs_pA']=float(np.max(abs(z[KACH]))*1000)
    q['RyR_sum_range']=[float(np.min(sum(z[n] for n in RYR))),float(np.max(sum(z[n] for n in RYR)))]
    q['phase_matched_ion_drift_uM_s']={}
    if len(i)>=2:
        i=i[-2:];f=(-40-v[i])/(v[i+1]-v[i]);tt=t[i]+f*(t[i+1]-t[i])
        for n in IONS:
            x=z[n][i]+f*(z[n][i+1]-z[n][i]);q['phase_matched_ion_drift_uM_s'][n]=float((x[1]-x[0])/(tt[1]-tt[0])*1000)
    return q

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cellml',type=Path)
    p.add_argument('--previous',type=Path);p.add_argument('--out',type=Path,default=Path('checkpoint_2_6b_2_results'))
    p.add_argument('--check-only',action='store_true');p.add_argument('--raw',action='store_true',help='Use unnormalized donor modulation as separate diagnostic branch')
    a=p.parse_args();jp=choose(a.previous/'integration_summary.json' if a.previous else None,'checkpoint_2_6b_1_results*/integration_summary.json');j=read(jp)
    if not j.get('no_feedback_metrics_pass') or not all(j.get('all_windows_PLB_in_bounds',{}).values()):raise ValueError('Need completed passing 2.6b.1')
    bp=jp.parent/'SAN_INTEGRATED_0_1_signal_only.mmt';base=myokit.load_model(str(bp));base.validate()
    if len(list(base.states()))!=37 or not j['GIRK_enabled'] or j['downstream_feedback_enabled']:raise ValueError('Unexpected parent')
    prior=j['models']['loewe_signal_only']['baseline'];set_initial(base,prior['end_state'])
    # Ensure transferred equations actually match the validated registry.
    for x in j['transfer']:
        if base.get(x['destination']).rhs().code()!=x['rhs']:raise ValueError('Parent signaling equation mismatch '+x['destination'])
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True);donor=donor_load(a.cellml,a.out)
    m,audit,transfer,raw_signals=build(base,donor,prior['signal_means'],a.raw)
    # Group defaults are off in saved diagnostic MMT; every experiment explicitly configures them.
    (a.out/'SAN_INTEGRATED_0_2_coupling_diagnostic.mmt').write_text(m.code(),encoding='utf-8')
    with (a.out/'coupling_registry.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['target','group','source','normalization','old_rhs','new_rhs'])
        for x in audit:w.writerow([x['target'],x['group'],x['source'],json.dumps(x['normalization']),x['old'],x['new']])
    extra=list(dict.fromkeys([CA]+IONS+RYR+[CAL,KACH,ITOT]+PARTS+OTHER+raw_signals))
    # The recorder's constant handling assumes only ISO/ACh inputs change. All
    # added group-dependent signals in extra are dynamic; exclude constants.
    extra=[n for n in extra if not m.get(n).is_constant()]
    def rec(s,iso,ach,duration=12,dt=.0001):
        z,q=recorder(m,s,iso,ach,duration,dt,extra=extra);return z,phase_stats(m,z,q)
    # Nonzero agonist + group switches + actual recording before long runs.
    s=make(m);configure(s,GROUPS);set_inputs(s,100,100);rec(s,100,100,2);set_inputs(s,0,0);rec(s,0,0,2)
    # All-off trajectory replay from identical phase and state.
    sc=make(base);sh=make(m);configure(sh,());set_inputs(sh,0,0)
    zn=sc.run(2,log=[base.time().qname(),V,CA],log_interval=.0001).npview();zh,_=rec(sh,0,0,2)
    errors={'Vm_mV':float(np.max(abs(np.asarray(zn[V])-zh[V]))),'Ca_nM':float(np.max(abs(np.asarray(zn[CA])-zh[CA]))*1e6)}
    if errors['Vm_mV']>.05 or errors['Ca_nM']>.2:raise ValueError('All-off regression failed '+str(errors))
    report={'status':'COUPLING_DIAGNOSTIC','parent_sha256':sha(bp),'parent_summary_sha256':sha(jp),'source_sha256':sha(a.cellml),'normalization':'raw donor' if a.raw else 'additive shifts minus basal; multiplicative responses divided by basal; GIRK donor direct','normalization_baseline':prior['signal_means'],'changes':audit,'transferred':transfer,'all_off_regression':errors,'groups':GROUPS,'cases':{},'protocol':{'conditioning_s':300,'exposure_s':600,'washout_s':300,'record_s':12,'sampled_bounds_only':True}}
    dump(a.out/'coupling_summary.json',report);print('Preflight passed; all-off regression:',errors,flush=True)
    if a.check_only:return
    # Condition the all-on model once at zero agonist; preserve phase/state for all branches.
    s=make(m);configure(s,GROUPS);set_inputs(s,0,0);s.run(300,log=myokit.LOG_NONE);initial=s.state();_,b=rec(s,0,0);report['baseline']=b
    report['baseline_delta']={k:(b['mean'][k]-prior['mean'][k] if k in b['mean'] else None) for k in ('rate_bpm','APD90_ms','Ca_amplitude_nM')}
    report['baseline_regression_pass']=all(report['baseline_delta'][k] is not None and abs(report['baseline_delta'][k])<=tol for k,tol in [('rate_bpm',.06),('APD90_ms',.2),('Ca_amplitude_nM',.2)])
    dump(a.out/'coupling_summary.json',report)
    cases=[('control',GROUPS,0,0)]+[(g+'_ISO100',(g,),100,0) for g in GROUPS if g!='GIRK']
    cases += [('CaL_both_ISO100',('CaL_perm','CaL_shift'),100,0),('GIRK_ACh100',('GIRK',),0,100),('without_CaL_ISO100',tuple(g for g in GROUPS if not g.startswith('CaL')),100,0)]
    cases += [(f'all_ISO{i}',GROUPS,i,0) for i in (10,100,250,1000)]+[(f'all_ACh{i}',GROUPS,0,i) for i in (10,100)]+[('all_combined',GROUPS,10,100)]
    for name,groups,iso,ach in cases:
        print(name,flush=True);q={'groups':groups,'ISO_nM':iso,'ACh_nM':ach};report['cases'][name]=q
        try:
            s.set_state(initial);s.set_time(0);configure(s,groups);set_inputs(s,iso,ach)
            _,q['acute']=rec(s,iso,ach);s.run(576,log=myokit.LOG_NONE);z,q['adapted']=rec(s,iso,ach)
            np.savez_compressed(a.out/(name+'_adapted.npz'),**{k:x[::5] for k,x in z.items()})
            if name in ('control','CaL_both_ISO100','all_ISO1000','all_ACh100'):
                start=s.state();now=s.time();replays=[]
                for fine in (False,True):
                    sim=make(m,fine);sim.set_state(start);sim.set_time(now);configure(sim,groups);set_inputs(sim,iso,ach);g,_=rec(sim,iso,ach,2,.00005 if fine else .0001);replays.append(g)
                g,h=replays;tn=m.time().qname()
                if len(g[tn])!=len(h[tn][::2]) or not np.allclose(g[tn],h[tn][::2],atol=1e-9,rtol=0):raise ValueError('Replay grid mismatch')
                q['solver_error']={n:float(np.max(abs(g[n]-h[n][::2]))) for n in [V,CA]+SIGNALS[:4]}
            set_inputs(s,0,0);_,q['acute_recovery']=rec(s,0,0);s.run(276,log=myokit.LOG_NONE);_,q['recovery']=rec(s,0,0)
            q['all_sampled_PLB_in_bounds']=all(q[k]['PLB_sampled_in_bounds'] for k in ('acute','adapted','acute_recovery','recovery'));q['status']='completed'
        except Exception as e:
            q['status']='failed';q['error']=str(e);q['traceback']=traceback.format_exc();print('FAILED',name,e,flush=True)
            s=make(m) # new independent experiment after failure, never within intervention
        dump(a.out/'coupling_summary.json',report)
    rows=[]
    for n,q in report['cases'].items():
        r={'case':n,'status':q['status'],'ISO_nM':q['ISO_nM'],'ACh_nM':q['ACh_nM']}
        for stage in ('adapted','recovery'):
            h=q.get(stage,{});r.update({stage+'_'+k:h.get('mean',{}).get(k) for k in ['rate_bpm','APD90_ms','Ca_amplitude_nM']});r[stage+'_PLB_max']=h.get('ranges',{}).get('PLBp.PLBp',[None,None])[1]
        rows.append(r)
    with (a.out/'coupling_comparison.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    fig,axs=plt.subplots(3,1,figsize=(14,10),sharex=True);xx=np.arange(len(rows))
    for ax,key,yl in zip(axs,['rate_bpm','APD90_ms','Ca_amplitude_nM'],['Complete-cycle rate (bpm)','APD90 (ms)','Ca amplitude (nM)']):
        for stage in ('adapted','recovery'):
            ax.plot(xx,[r[stage+'_'+key] if r[stage+'_'+key] is not None else np.nan for r in rows],'o',label=stage)
        ax.set_ylabel(yl);ax.grid(alpha=.2);ax.legend()
    axs[-1].set_xticks(xx,[r['case'] for r in rows],rotation=55,ha='right');fig.tight_layout();fig.savefig(a.out/'coupling_dependence.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)

if __name__=='__main__':main()
