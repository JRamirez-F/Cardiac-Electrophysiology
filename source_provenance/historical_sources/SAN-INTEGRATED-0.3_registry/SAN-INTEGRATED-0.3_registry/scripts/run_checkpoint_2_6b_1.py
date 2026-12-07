"""2.6b.1: one-way Linder signaling transfer into the bookkeeping-corrected Loewe SAN.
No signaling outputs feed back to the membrane or Ca fluxes yet. Native seconds,
mV, nA, mM; the new agonist inputs are nM. Both parent models remain immutable.
Requires previous scripts, checkpoint_2_6a_results/bookkeeping_candidate.mmt,
checkpoint_2_6a_followup_results/followup_summary.json, checkpoint_2_4c_results/
plb_reconciliation.json, and the original Linder CellML file.
"""
import argparse, hashlib, json, csv
from pathlib import Path
import numpy as np
import myokit, myokit.formats
from run_checkpoint_2_2 import metrics, dump, plt
from run_checkpoint_2_4a_v5 import (SHA, repair_interfaces, merge_component_connections,
    repair_units, patch_alpha, split_log_signals, assemble_record)
from run_checkpoint_2_6a import ACH, ISO, CAL, PARTS, KACH, ITOT, OTHER, IONS, RYR, V, CA
from run_checkpoint_2_6a_followup import make

MOD='Rate_modulation_experiments.'
NEW_ISO=MOD+'Iso_cas'; NEW_ACH=MOD+'ACh_cas'; ENABLE='i_KACh.ACh_on'
COMPONENTS=('cAMP','PKA','PLBp','ATPi')
SIGNALS=['cAMP.cAMP','PKA.PKA','PLBp.PLBp','ATPi.ATPi','cAMP.diff_cAMP',
         'PLBp.diff_PLBp','cAMP.kiso','cAMP.kach','cAMP.k1','cAMP.k2','cAMP.k3',
         'PLBp.k4','PLBp.k5','Ca_buffering.fCMi']
EXTERNAL={'Ca_buffering.fCMi','Ca_buffering.kb_CM','Ca_buffering.kf_CM'}
DYNAMIC={'cAMP.cAMP','PLBp.PLBp'}
CASES=[('control',0,0),('ISO10',10,0),('ISO100',100,0),('ISO250',250,0),
       ('ISO1000',1000,0),('ACh100',0,100),('combined',10,100)]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def literal(m,n,x):
    v=m.get(n);v.set_rhs(myokit.Number(x,v.unit()))
def choose(path,pattern):
    if path is not None:return path
    f=sorted(Path('.').glob(pattern))
    if len(f)!=1:raise ValueError('Supply explicit path for '+pattern+': '+str(f))
    return f[0]
def state_map(m):return dict(zip((v.qname() for v in m.states()),map(float,m.initial_values(as_floats=True))))
def set_initial(m,values):
    names=[v.qname() for v in m.states()]
    if set(names)!=set(values):raise ValueError('State mismatch: '+str(set(names)^set(values)))
    m.set_initial_values([values[n] for n in names])
def set_inputs(s,iso,ach):
    x=np.asarray(s.state());t=s.time()
    s.set_constant(NEW_ISO,iso);s.set_constant(NEW_ACH,ach)
    if not np.array_equal(x,s.state()) or t!=s.time():raise ValueError('Unexpected state/time reset')

def transplant(base,donor):
    m=base.clone();before={v.qname():v.rhs().code() for v in base.variables(deep=True)}
    literal(m,ENABLE,1)
    source=[];mapping={}; audit=[]
    for name in (NEW_ISO,NEW_ACH):
        d=donor.get(name);c=m.get(MOD[:-1]);v=c.add_variable(d.name());v.set_unit(d.unit());v.set_rhs(myokit.Number(0,d.unit()))
        mapping[myokit.Name(d)]=myokit.Name(v)
        audit.append({'source':name,'destination':name,'kind':'new input','unit':str(d.unit()),'rhs':v.rhs().code()})
    for name in COMPONENTS:
        dc=donor.get(name);c=m.add_component(name)
        for d in dc.variables(deep=True):
            if d.parent()!=dc:raise ValueError('Unexpected nested variable: '+d.qname())
            v=c.add_variable(d.name());v.set_unit(d.unit());source.append((d,v));mapping[myokit.Name(d)]=myokit.Name(v)
    # No implicit dependency matching: only these three known calcium-buffer
    # variables are permitted to be read from the original backbone.
    inputs=[]
    for name in sorted(EXTERNAL):
        d=donor.get(name);v=m.get(name)
        if d.unit()!=v.unit():raise ValueError('External unit mismatch: '+name+' '+str(d.unit())+' vs '+str(v.unit()))
        mapping[myokit.Name(d)]=myokit.Name(v)
        inputs.append({'source':name,'destination':name,'unit':str(v.unit()),'donor_rhs':d.rhs().code(),'receiver_rhs':v.rhs().code()})
    # No time-dependent forcing or state derivatives are expected in these RHSs.
    for d,v in source:
        unknown=set(d.rhs().references())-set(mapping)
        if unknown:raise ValueError('Unmapped references in '+d.qname()+': '+str(unknown))
        v.set_rhs(d.rhs().clone(subst=mapping))
        if d.is_state():v.promote(initial_value=donor.initial_values(as_floats=True)[d.index()])
        if v.rhs().code()!=d.rhs().code():raise ValueError('Transferred RHS differs: '+d.qname())
        audit.append({'source':d.qname(),'destination':v.qname(),'kind':'state' if d.is_state() else 'algebraic/literal','unit':str(v.unit()),'rhs':v.rhs().code()})
    new_states={v.qname() for v in m.states()}-{v.qname() for v in base.states()}
    if new_states!=DYNAMIC:raise ValueError('Unexpected transferred states: '+str(new_states))
    for n,rhs in before.items():
        if n!=ENABLE and m.get(n).rhs().code()!=rhs:raise ValueError('Backbone changed: '+n)
    m.validate()
    return m,audit,inputs

def recorder(m,s,iso,ach,duration=12,dt=.0001,extra=()):
    tn=m.time().qname();dn='dot('+V+')'
    names=list(dict.fromkeys([tn,V,dn]+SIGNALS+list(extra)))
    dyn,con=split_log_signals(m,names,dn)
    constants=m.clone();literal(constants,NEW_ISO,iso);literal(constants,NEW_ACH,ach)
    z=assemble_record(s.run(duration,log=dyn,log_interval=dt).npview(),dyn,{n:float(constants.get(n).eval()) for n in con},tn)
    if not all(np.isfinite(x).all() for x in z.values()):raise ValueError('Nonfinite trace')
    for n in [CA,'cAMP.cAMP','ATPi.ATPi']+[k for k in IONS if k in z]:
        if n in z and z[n].min()<=0:raise ValueError('Nonpositive concentration: '+n)
    t=(z[tn]-z[tn][0])*1000;rows,_=metrics(t,z[V],z[CA]*1e6,z[dn]/1000)
    mean={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','rate_bpm','DDR100_mV_per_s') and all(r[k] is not None for r in rows)} if rows else {}
    if 'cycle_length_ms' in mean:mean['rate_bpm']=60000/mean['cycle_length_ms']
    q={'mean':mean,'complete_cycles':len(rows),'ascending_crossings':int(np.sum((z[V][:-1]<-40)&(z[V][1:]>=-40))),
       'ranges':{n:[float(z[n].min()),float(z[n].max())] for n in names if n!=tn},
       'signal_means':{n:float(z[n].mean()) for n in SIGNALS},
       'PLB_sampled_in_bounds':bool(z['PLBp.PLBp'].min()>=0 and z['PLBp.PLBp'].max()<=1),
       'end_state':dict(zip((v.qname() for v in m.states()),map(float,s.state())))}
    if CAL in z:
        q['ICaL_residual_pA']=float(np.max(abs(z[CAL]-sum(z[n] for n in PARTS)))*1000)
        q['species_current_residual_pA']=float(np.max(abs(z[ITOT]-sum(z[n] for n in PARTS+OTHER+[KACH])))*1000)
        if max(q['ICaL_residual_pA'],q['species_current_residual_pA'])>1e-6:raise ValueError('Current bookkeeping regression')
    return z,q

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cellml',type=Path)
    p.add_argument('--backbone',type=Path,default=Path('checkpoint_2_6a_results/bookkeeping_candidate.mmt'))
    p.add_argument('--followup',type=Path);p.add_argument('--plb',type=Path);p.add_argument('--out',type=Path,default=Path('checkpoint_2_6b_1_results'));p.add_argument('--check-only',action='store_true');a=p.parse_args()
    a.followup=choose(a.followup,'checkpoint_2_6a_followup_results*/followup_summary.json');a.plb=choose(a.plb,'checkpoint_2_4c_results*/plb_reconciliation.json')
    f=read(a.followup);ref=read(a.plb);raw=a.cellml.read_bytes()
    if sha(a.backbone)!=f['candidate_sha256'] or sha(a.backbone)!='9dce19b482e0086cc911b44d89ed05a2a8307c794c5d613613fd485c32a3245d':raise ValueError('Backbone hash mismatch: use the exact tested 2.6a MMT')
    if ref['source_sha256']!=SHA or sha(a.cellml)!=SHA:raise ValueError('Linder source mismatch')
    if len(f['branches'])!=13 or any(x['status']!='completed' for x in f['branches'].values()):raise ValueError('Incomplete follow-up')
    if f['GIRK_same_state_test']['absolute_error']>1e-9:raise ValueError('GIRK audit failed')
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True)
    fixed,_=repair_interfaces(raw);fixed,_=merge_component_connections(fixed);fixed,_=repair_units(fixed)
    cp=a.out/'linder_import_repaired.cellml';cp.write_bytes(fixed)
    donor=myokit.formats.importer('cellml').model(str(cp));regularization=patch_alpha(donor)
    for n,x in [(MOD+'ANS',1),(MOD+'ACh',0),(MOD+'Iso_1_uM',0),(NEW_ISO,0),(NEW_ACH,0)]:literal(donor,n,x)
    if donor.get('PLBp.kPP1').eval()!=23575:raise ValueError('Unexpected kPP1')
    literal(donor,'PLBp.kPP1',23850)
    saved=ref['variants']['table_kPP1_only']['baseline']['end_state'];set_initial(donor,saved);donor.validate()
    base=myokit.load_model(str(a.backbone));base.validate()
    if len(list(base.states()))!=35 or len(list(donor.states()))!=35:raise ValueError('Unexpected parent state count')
    for m in (base,donor):
        if m.time().unit()!=myokit.parse_unit('s'):raise ValueError('Expected seconds')
    for n in (ACH,ISO,ENABLE):
        if base.get(n).eval()!=0:raise ValueError('Unexpected backbone default '+n)
    hybrid,transfer,external=transplant(base,donor)
    # Initialize from the exact same phase of the validated Loewe backbone;
    # the two added states use the corrected donor's conditioned values.
    hb=state_map(base);hb.update({n:saved[n] for n in DYNAMIC});set_initial(hybrid,hb)
    control=base.clone();literal(control,ENABLE,1);control.validate()
    extra=[CA]+IONS+RYR+[CAL,KACH,ITOT]+PARTS+OTHER
    (a.out/'SAN_INTEGRATED_0_1_signal_only.mmt').write_text(hybrid.code(),encoding='utf-8')
    with (a.out/'integration_registry.csv').open('w',newline='',encoding='utf-8') as handle:
        w=csv.writer(handle);w.writerow(['qname','unit','state','initial_value','rhs','provenance'])
        for var in hybrid.variables(deep=True):
            n=var.qname(); origin=('Linder corrected signaling' if n in {x['destination'] for x in transfer} else 'Loewe bookkeeping candidate')
            if n==ENABLE:origin='Loewe; GIRK enabled after 2.6a follow-up'
            w.writerow([n,str(var.unit()),var.is_state(),hb.get(n,''),var.rhs().code(),origin])
    report={'status':'SIGNAL_ONLY_DIAGNOSTIC','backbone_sha256':sha(a.backbone),'followup_sha256':sha(a.followup),'linder_sha256':sha(a.cellml),'plb_summary_sha256':sha(a.plb),'repaired_linder_sha256':sha(cp),'regularization':regularization,'transfer':transfer,'external_dependencies':external,'state_count':len(list(hybrid.states())),'legacy_inputs':{'ACh_mM':0,'ISO_binary':0},'GIRK_enabled':True,'downstream_feedback_enabled':False,'protocol':{'conditioning_s':600,'exposure_s':600,'recovery_s':300,'windows_s':12,'sampled_bounds_only':True},'models':{}}
    # Short same-phase trajectory regression; the added subsystem must not feed back.
    sc=make(control);sh=make(hybrid);set_inputs(sh,0,0)
    zn=sc.run(12,log=[control.time().qname(),V,CA],log_interval=.0001).npview();zh,q=recorder(hybrid,sh,0,0,12,extra=extra)
    e={'Vm_mV':float(np.max(abs(np.asarray(zn[V])-zh[V]))),'Ca_nM':float(np.max(abs(np.asarray(zn[CA])-zh[CA]))*1e6)};report['same_phase_backbone_regression']=e
    if e['Vm_mV']>.05 or e['Ca_nM']>.2:raise ValueError('Backbone trajectory regression failed: '+str(e))
    # Every target variable is resolved and actual recording + input switch tested before conditioning.
    models={'linder_corrected':donor,'loewe_signal_only':hybrid}
    for label,m in models.items():
        s=make(m);ex=extra if label=='loewe_signal_only' else [CA]
        set_inputs(s,250,100);recorder(m,s,250,100,2,extra=ex);set_inputs(s,0,0);recorder(m,s,0,0,2,extra=ex)
        print('Preflight passed:',label,flush=True)
    dump(a.out/'integration_summary.json',report)
    if a.check_only:return
    for label,m in models.items():
        ex=extra if label=='loewe_signal_only' else [CA]
        s=make(m);set_inputs(s,0,0);s.run(600,log=myokit.LOG_NONE);initial=s.state();z,b=recorder(m,s,0,0,extra=ex)
        r={'baseline':b,'cases':{}};report['models'][label]=r
        expected=(f['branches']['control_GIRK_on']['adapted']['mean'] if label=='loewe_signal_only' else ref['variants']['table_kPP1_only']['baseline']['mean'])
        for k,tol in [('rate_bpm',.06),('APD90_ms',.2),('Ca_amplitude_nM',.2)]:
            if abs(b['mean'][k]-expected[k])>tol:raise ValueError('Baseline regression failed '+label+' '+k)
        for case,iso,ach in CASES:
            print(label,case,flush=True);s.set_state(initial);s.set_time(0);set_inputs(s,iso,ach)
            q={'ISO_nM':iso,'ACh_nM':ach};r['cases'][case]=q
            z,q['acute']=recorder(m,s,iso,ach,extra=ex)
            s.run(276,log=myokit.LOG_NONE);z,q['at_300s']=recorder(m,s,iso,ach,extra=ex)
            s.run(288,log=myokit.LOG_NONE);z,q['adapted']=recorder(m,s,iso,ach,extra=ex)
            np.savez_compressed(a.out/f'{label}_{case}_adapted.npz',**z)
            if case in ('control','ISO1000','ACh100'):
                start=s.state();now=s.time();std=make(m);fine=make(m,True)
                for sim in (std,fine):sim.set_state(start);sim.set_time(now);set_inputs(sim,iso,ach)
                g,_=recorder(m,std,iso,ach,2,extra=ex);h,_=recorder(m,fine,iso,ach,2,.00005,extra=ex)
                tn=m.time().qname()
                if len(g[tn])!=len(h[tn][::2]) or not np.allclose(g[tn],h[tn][::2],atol=1e-9,rtol=0):raise ValueError('Replay grid mismatch')
                q['solver_error']={n:float(np.max(abs(g[n]-h[n][::2]))) for n in [V,CA]+SIGNALS[:4]}
            set_inputs(s,0,0);z,q['acute_recovery']=recorder(m,s,0,0,extra=ex);s.run(276,log=myokit.LOG_NONE);z,q['recovery']=recorder(m,s,0,0,extra=ex)
            q['all_sampled_PLB_in_bounds']=all(q[k]['PLB_sampled_in_bounds'] for k in ('acute','at_300s','adapted','acute_recovery','recovery'))
            dump(a.out/'integration_summary.json',report)
    # Explicit no-feedback assessment, not a chronotropic validation of hybrid.
    r=report['models']['loewe_signal_only'];report['max_hybrid_adapted_rate_delta_bpm']=max(abs(q['adapted']['mean']['rate_bpm']-r['baseline']['mean']['rate_bpm']) for q in r['cases'].values())
    report['max_hybrid_adapted_APD90_delta_ms']=max(abs(q['adapted']['mean']['APD90_ms']-r['baseline']['mean']['APD90_ms']) for q in r['cases'].values())
    report['no_feedback_metrics_pass']=bool(report['max_hybrid_adapted_rate_delta_bpm']<=.06 and report['max_hybrid_adapted_APD90_delta_ms']<=.2)
    report['all_windows_PLB_in_bounds']={label:all(q['all_sampled_PLB_in_bounds'] for q in r['cases'].values()) for label,r in report['models'].items()}
    dump(a.out/'integration_summary.json',report)
    fig,axs=plt.subplots(2,3,figsize=(13,7));labels=[c[0] for c in CASES]
    for label,r in report['models'].items():
        q=[r['cases'][c]['adapted'] for c in labels]
        vals=[[x['mean'].get('rate_bpm',np.nan) for x in q]]+[[x['signal_means'][n]*scale for x in q] for n,scale in [('cAMP.cAMP',1000),('PKA.PKA',1),('PLBp.PLBp',1),('ATPi.ATPi',1),('Ca_buffering.fCMi',1)]]
        for ax,y,title in zip(axs.flat,vals,['Complete-cycle frequency (bpm)','cAMP (µM)','PKA (model units)','PLBp (raw fraction)','ATPi (mM)','Calmodulin Ca-bound fraction']):
            ax.plot(labels,y,'o-',label=label);ax.set_ylabel(title);ax.tick_params(axis='x',rotation=35);ax.grid(alpha=.2)
    axs[1,0].axhline(1,color='gray',ls=':');axs[0,0].legend(fontsize=8);fig.tight_layout();fig.savefig(a.out/'integration_dependence.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)

if __name__=='__main__':main()
