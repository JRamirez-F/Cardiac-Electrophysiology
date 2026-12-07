"""Freeze the exact, functionally tested SAN-INTEGRATED-0.3 working profile.
No integration, fitting, equation editing or replacement of existing files.
Run beside the previous SAN scripts/results. Requires Myokit for parsing MMT.
"""
import argparse, csv, hashlib, json, math, platform, shutil
from pathlib import Path
import myokit

PROFILE='SAN-INTEGRATED-0.3'
EXPECTED='5a6e320e9288eed90ed080687dea13689c70d102e4bde382dcb0518e8043d318'
LOEWE='478f28638f84e6383bb3f75e7264cbe5cc06a4bc198ca7db09542f0cd6f09201'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def save(p,x): p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def require(ok,msg):
    if not ok: raise ValueError(msg)
def locate(root, explicit, pattern, name, expected):
    candidates=[explicit/name] if explicit else sorted(root.glob(pattern))
    found=[p for p in candidates if p.is_file() and sha(p)==expected]
    require(len(found)==1, 'Need exactly one hash-matching '+name+'; candidates: '+str(candidates))
    return found[0]
def checked(p,h):
    require(p.is_file() and sha(p)==h,'Missing or hash mismatch: '+str(p)); return p

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ('validation','previous','shift','causal'):ap.add_argument('--'+n,type=Path)
    ap.add_argument('--root',type=Path,default=Path('.'))
    ap.add_argument('--loewe',type=Path)
    ap.add_argument('--linder',type=Path)
    ap.add_argument('--out',type=Path,default=Path('SAN-INTEGRATED-0.3_registry'))
    ap.add_argument('--check-only',action='store_true');a=ap.parse_args();r=a.root
    vp=locate(r,a.validation,'checkpoint_2_6c_results*/validation_summary.json','validation_summary.json',EXPECTED);j=read(vp)
    mp=checked(vp.parent/'SAN_INTEGRATED_0_3_candidate.mmt',j['candidate_sha256'])
    pp=locate(r,a.previous,'checkpoint_2_6b_2_results*/coupling_summary.json','coupling_summary.json',j['parent_summary_sha256']);p=read(pp)
    pm=checked(pp.parent/'SAN_INTEGRATED_0_2_coupling_diagnostic.mmt',j['parent_sha256'])
    sp=locate(r,a.shift,'checkpoint_2_6b_4_results*/shift_summary.json','shift_summary.json',j['shift_summary_sha256']);s=read(sp)
    cp=locate(r,a.causal,'checkpoint_2_6b_3_results*/causal_summary.json','causal_summary.json',s['causal_summary_sha256']);c=read(cp)
    require(s['parent_model_sha256']==sha(pm)==c['parent_model_sha256'] and s['parent_summary_sha256']==sha(pp)==c['parent_summary_sha256'],'Broken diagnostic lineage')
    lp=checked(a.loewe or r/'LoeweLutzFabbriSeveri.cellml',LOEWE)
    dp=checked(a.linder or r/'HumanSAN_Fabbri_Linder_2025.cellml',p['source_sha256'])
    require(j['change']['gain']==.5 and j['change']['k1_unchanged'] and j['change']['all_groups_default_enabled'],'Unexpected candidate settings')
    require(len(j['cases'])==14 and j['sequence']['status']=='completed' and len(j['sequence']['stages'])==5,'Incomplete validation')
    require(all(v['status']=='completed' and v['recovery_pass'] for v in j['cases'].values()),'Branch failed')
    stages=[(n+'/'+phase,v[phase]) for n,v in j['cases'].items() for phase in ('exposure','recovery')]+list(j['sequence']['stages'].items())
    require(all(v['sampled_PLB_in_bounds'] and v['late']['complete_cycles']>0 for _,v in stages),'Failed sampled bounds or automaticity')
    windows=[v[k] for _,v in stages for k in ('acute','late')]
    ions=('Nai_concentration.Nai','Ki_concentration.Ki','Ca_dynamics.Cai','Ca_dynamics.Ca_sub','Ca_dynamics.Ca_nsr','Ca_dynamics.Ca_jsr')
    require(all(math.isfinite(w['ranges'][n][0]) and w['ranges'][n][0]>0 for w in windows for n in ions),'Invalid ion sample')
    replays=[v['solver_replay'] for v in j['cases'].values() if 'solver_replay' in v]
    require(len(replays)==6,'Missing solver replay')
    m=myokit.load_model(str(mp));m.validate();parent=myokit.load_model(str(pm));parent.validate()
    names=[v.qname() for v in m.states()];initial=dict(zip(names,m.initial_values(as_floats=True)))
    require(len(names)==37 and m.binding('pace') is None,'Unexpected model state count/pacing')
    require(set(initial)==set(p['baseline']['end_state']) and all(math.isclose(initial[n],p['baseline']['end_state'][n],rel_tol=1e-13,abs_tol=1e-15) for n in names),'Unexpected starting state')
    require(m.get('cAMP.k1').rhs().code()==parent.get('cAMP.k1').rhs().code(),'AC feedback differs')
    shift=j['change']['target'];expected=myokit.parse_expression(j['change']['new'],context=m.get(shift))
    actual=myokit.parse_expression(m.get(shift).rhs().code(),context=m.get(shift))
    require(actual==expected or actual.code()==expected.code(),'Shift equation mismatch')
    pv={v.qname():v for v in parent.variables(deep=True)};mv={v.qname():v for v in m.variables(deep=True)}
    require(set(pv)==set(mv),'Unexpected variable set')
    changed=[n for n,v in mv.items() if v.rhs().code()!=pv[n].rhs().code()]
    allowed={shift}|{'autonomic_coupling.enable_'+g for g in p['groups']}
    require(set(changed)<=allowed and shift in changed,'Unexpected RHS changes: '+str(changed))
    for g in p['groups']:require(m.get('autonomic_coupling.enable_'+g).eval()==1,'Disabled group '+g)
    for n in ('Iso_cas','ACh_cas','Iso_1_uM','ACh'):
        require(m.get('Rate_modulation_experiments.'+n).eval()==0,'Nonzero basal input '+n)
    stats={'completed_branches':14,'recovery_passes':14,'sequence_stages':5,
           'sampled_PLB_range':[min(v['sampled_PLB_range'][0] for _,v in stages),max(v['sampled_PLB_range'][1] for _,v in stages)],
           'max_ICaL_residual_pA':max(w['ICaL_residual_pA'] for w in windows),
           'max_species_current_residual_pA':max(w['species_current_residual_pA'] for w in windows),
           'RyR_sum_range':[min(w['RyR_sum_range'][0] for w in windows),max(w['RyR_sum_range'][1] for w in windows)],
           'max_solver_replay_errors':{k:max(x[k] for x in replays) for k in replays[0]},
           'max_recovery_errors':{k:max(v['recovery_errors'][k] for v in j['cases'].values()) for k in j['basal_regression_errors']},
           'basal_metrics':j['baseline']['mean']}
    print('Verified exact model and diagnostic lineage; 14/14 branches, 5/5 stages, 37 states.')
    if a.check_only:return
    require(not a.out.exists() and not Path(str(a.out)+'.zip').exists(),'Output exists; choose new --out; never overwrite a profile')
    a.out.mkdir();(a.out/'references').mkdir();(a.out/'diagnostics').mkdir();(a.out/'scripts').mkdir()
    for src,dst in [(mp,a.out/mp.name),(vp,a.out/vp.name),(pm,a.out/'diagnostics'/pm.name),(pp,a.out/'diagnostics'/pp.name),(sp,a.out/'diagnostics'/sp.name),(cp,a.out/'diagnostics'/cp.name),(lp,a.out/'references'/lp.name),(dp,a.out/'references'/dp.name)]:shutil.copy2(src,dst)
    for f in sorted(r.glob('run_checkpoint_2*.py')):shutil.copy2(f,a.out/'scripts'/f.name)
    save(a.out/'initial_state.json',{'profile':PROFILE,'model_sha256':sha(mp),'state_order':names,'values':initial,'time_s':0,'note':'Exact candidate MMT starting state; not the phase-shifted validation end_state.'})
    direct={x['target']:x for x in p['changes']};trans={x['destination']:x for x in p['transferred']}
    with (a.out/'equation_registry.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['qname','kind','unit','rhs','initial_state_value','parent_0_2_rhs','provenance','source_variable','normalization'])
        for n,v in sorted(mv.items()):
            x=direct.get(n,trans.get(n,{}));prov='2.6c integration assumption' if n==shift else ('2.6b.2 donor coupling' if n in direct else ('2.6b.2 donor transfer' if n in trans else ('2.6c enabled switch' if n in changed else 'Inherited 0.2; see earlier checkpoint lineage')))
            w.writerow([n,'state' if v.is_state() else 'literal' if v.is_literal() else 'constant' if v.is_constant() else 'bound' if v.binding() else 'algebraic',str(v.unit()),v.rhs().code(),initial.get(n,''),pv[n].rhs().code(),prov,x.get('source',''),json.dumps(x.get('normalization'))])
    manifest={'profile':PROFILE,'status':'FROZEN_WORKING_CANDIDATE_NOT_PUBLISHED_REFERENCE','model_sha256':sha(mp),'validation_sha256':sha(vp),'state_count':37,'gain':.5,'gain_is_empirical_integration_assumption':True,'alternatives':{'0.75':'retained diagnostic; not integrated-validated','1.0':'unchanged parent; persistent arrest and PLB >1 at ISO 250 nM','0.0':'retained reduced-response diagnostic'},'revisit_triggers':['Human ICaL activation-shift data','coupling/source-sink effects','combined pharmacology or ion stress','biochemical bounds or nonrecovery','independent quantitative validation'], 'native_units':{'time':'s','voltage':'mV','current':'nA','concentration':'mM','agonist_input':'nM'},'solver':{'standard':{'atol':1e-9,'rtol':1e-8,'max_step_s':.001},'refined':{'atol':1e-11,'rtol':1e-10,'max_step_s':.0001}},'sources':{'Loewe backbone':{'doi':'10.1016/j.bpj.2019.07.037','source_sha256':sha(lp),'note':'Intended source recorded by 2.2; source identity not independently verified there.'},'Linder signaling':{'doi':'10.1113/JP287557','source_sha256':sha(dp)}},'limitations':['Sampled bounds, not proof of global invariance.','RyR sum conserved near 0.997269, not exactly 1; inherited initialization limitation.','PLB reaches 0.9915 at high ISO; untested combinations may violate bounds.','Isolated-cell functional validation, not tissue or clinical validation.','No independent human calibration of gain.','No blanket redistribution license asserted for third-party sources.','Equation registry preserves literals and immediate parent provenance; earlier parameter-level citations still require review.'], 'results':stats,'environment':{'python':platform.python_version(),'myokit':myokit.__version__}}
    save(a.out/'manifest.json',manifest)
    with (a.out/'validation_metrics.csv').open('w',newline='',encoding='utf-8') as f:
        keys=list(j['baseline']['mean']);w=csv.writer(f);w.writerow(['stage','window']+keys+['sampled_PLB_min','sampled_PLB_max'])
        for n,v in stages:
            for k in ('acute','late'):w.writerow([n,k]+[v[k]['mean'].get(x,'') for x in keys]+v['sampled_PLB_range'])
    (a.out/'README.md').write_text('# SAN-INTEGRATED-0.3\n\nFrozen working candidate, not a published model or clinical tool. Gain 0.5 is provisional. Revisit the archived 0.75/1.0 branches when new data or coupled-cell validation warrant it. No equations or initial states were changed during consolidation. Keep this directory and ZIP immutable; create a new version for any change. Local research archive only pending source-license review. See manifest.json for constraints and sources; equation_registry.csv records native equations and immediate provenance.\n',encoding='utf-8')
    save(a.out/'checksums.json',{f.relative_to(a.out).as_posix():sha(f) for f in sorted(a.out.rglob('*')) if f.is_file()})
    archive=shutil.make_archive(str(a.out),'zip',root_dir=a.out.parent,base_dir=a.out.name)
    print('Frozen local registry:',a.out.resolve());print('Archive:',archive)
if __name__=='__main__':main()
