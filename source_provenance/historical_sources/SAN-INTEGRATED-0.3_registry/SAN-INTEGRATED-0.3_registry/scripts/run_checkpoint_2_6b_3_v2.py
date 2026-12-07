"""2.6b.3: causal diagnostic of sustained SAN depolarization.
Requires the exact successful 2.6b.2 summary and saved diagnostic MMT,
plus the existing checkpoint scripts. No fitting, clipping, or source overwrite.
An optional diagnostic switch replaces only calcium-dependent AC rate k1
with its measured basal value. This is not a proposed production model.
"""
import argparse, json, csv
from pathlib import Path
import numpy as np
import myokit
from run_checkpoint_2_6b_2 import (GROUPS, COMP, configure, phase_stats,
    make, set_inputs, recorder, set_initial, sha, read, choose, dump,
    CA, V, IONS, RYR, CAL, KACH, ITOT, PARTS, OTHER, plt, NEW_ISO, NEW_ACH)

EXPECTED_SUMMARY='bc81a79deb278c043c81851b5b489d4fc06ae01822abbe2194602048b3093ed3'
K1='cAMP.k1'
SW='autonomic_coupling.diagnostic_freeze_k1'
FAILURES=('CaL_both_ISO100','all_ISO250','all_ISO1000')

def verify_parent_rhs(model, name, recorded):
    """Compare parsed expressions in the same variable context, not raw text.

    In-memory Number(-x) and a reloaded signed literal can have different
    printed forms. Parse both strings before comparing. No numeric tolerance,
    algebraic approximation, or bypass of a genuine mismatch is allowed.
    """
    variable = model.get(name)
    actual = variable.rhs().code()
    if actual == recorded:
        return 'exact_text'
    expected_expr = myokit.parse_expression(recorded, context=variable)
    actual_expr = myokit.parse_expression(actual, context=variable)
    if expected_expr == actual_expr or expected_expr.code() == actual_expr.code():
        return 'equivalent_parsed_expression'
    raise ValueError(
        'Parent equation mismatch for ' + name
        + '\nRecorded: ' + recorded
        + '\nLoaded:   ' + actual
        + '\nParsed recorded: ' + expected_expr.code()
        + '\nParsed loaded:   ' + actual_expr.code())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--previous',type=Path,help='Directory containing the exact 2.6b.2 summary and MMT')
    p.add_argument('--out',type=Path,default=Path('checkpoint_2_6b_3_results'))
    p.add_argument('--check-only',action='store_true')
    a=p.parse_args()
    jp=choose(a.previous/'coupling_summary.json' if a.previous else None,'checkpoint_2_6b_2_results*/coupling_summary.json')
    if sha(jp)!=EXPECTED_SUMMARY:raise ValueError('Select the exact uploaded 2.6b.2 summary (not preflight or raw mode)')
    j=read(jp);mp=jp.parent/'SAN_INTEGRATED_0_2_coupling_diagnostic.mmt'
    m=myokit.load_model(str(mp));m.validate()
    if len(list(m.states()))!=37 or not j['baseline_regression_pass']:raise ValueError('Unexpected parent')
    verification = {}
    for c in j['changes']:
        verification[c['target']] = verify_parent_rhs(m,c['target'],c['new'])
    for c in j['transferred']:
        verification[c['destination']] = verify_parent_rhs(m,c['destination'],c['new_rhs'])
    print('Parent equation audit passed:', len(verification), 'equations;',
          sum(v != 'exact_text' for v in verification.values()), 'matched after parsing',flush=True)
    for n in FAILURES:
        if j['cases'][n]['adapted']['complete_cycles'] or j['cases'][n]['recovery']['complete_cycles']:raise ValueError('Unexpected source outcome '+n)
    set_initial(m,j['baseline']['end_state'])
    v=m.get(K1);old=v.rhs().clone();basal=j['baseline']['signal_means'][K1]
    # k1 remains algebraic; all 37 dynamic states evolve continuously.
    sw=m.get(COMP).add_variable('diagnostic_freeze_k1');sw.set_unit(myokit.units.dimensionless);sw.set_rhs(0)
    v.set_rhs(myokit.If(myokit.More(myokit.Name(sw),myokit.Number(0)),myokit.Number(basal,v.unit()),old))
    m.validate()
    extra=list(dict.fromkeys(IONS+RYR+[CA,CAL,KACH,ITOT]+PARTS+OTHER+['Ca_buffering.fCMi']))
    extra=[n for n in extra if not m.get(n).is_constant()]
    def rec(s,iso,ach,duration=12,dt=.0001):
        # recorder reconstructs constants from the model defaults; k1 is dynamic
        # with the switch present, so the logged value is the actual runtime k1.
        z,q=recorder(m,s,iso,ach,duration,dt,extra=extra)
        return z,phase_stats(m,z,q)
    def config(s,groups,freeze,iso,ach):
        before=np.asarray(s.state());t=s.time()
        configure(s,groups);s.set_constant(SW,int(freeze));set_inputs(s,iso,ach)
        if not np.array_equal(before,s.state()) or t!=s.time():raise ValueError('State/time reset')
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True)
    report={'status':'CAUSAL_DIAGNOSTIC','parent_model_sha256':sha(mp),'parent_summary_sha256':sha(jp),'parent_equation_verification':verification,'change':{'target':K1,'old':old.code(),'new':v.rhs().code(),'fixed_basal':basal,'production_candidate':False},'cases':{}}
    # Preflight: zero agonist, switch off/on from the same initial state.
    s=make(m);config(s,GROUPS,False,0,0);_,q=rec(s,0,0,2)
    s=make(m);config(s,GROUPS,True,0,0);z,q=rec(s,0,0,2)
    if np.max(abs(z[K1]-basal))>1e-12:raise ValueError('Diagnostic switch did not hold k1')
    s=make(m);config(s,GROUPS,True,100,0);rec(s,100,0,2)
    dump(a.out/'causal_summary.json',report);print('Preflight passed',flush=True)
    if a.check_only:return
    # Each branch begins independently. Within an intervention there are no resets.
    # Prevention: isolate Ca -> AC feedback while preserving downstream coupling.
    # A basal control and intact all_ISO250 replay establish regression/reference.
    jobs=[('control_frozen_k1','prevention','control',True,None),
          ('all_ISO250_intact','prevention','all_ISO250',False,None)]
    jobs += [(n+'_frozen_k1','prevention',n,True,None) for n in (*FAILURES,'all_ISO100')]
    # Rescue: start from the exact already-washed-out arrested state. No agonists
    # are added and no individual state is replaced during the rescue interval.
    for n in ('CaL_both_ISO100','all_ISO250'):
        jobs.extend((n+'_rescue_'+tag,'rescue',n,freeze,disable) for tag,freeze,disable in
                    [('intact',False,None),('freeze_k1',True,None),('shift_off',False,'CaL_shift'),('perm_off',False,'CaL_perm')])
    traces={}
    for label,kind,name,freeze,disable in jobs:
        print(label,flush=True);ref=j['cases'][name];groups=tuple(g for g in ref['groups'] if g!=disable)
        s=make(m);iso=ref['ISO_nM'] if kind=='prevention' else 0;ach=ref['ACh_nM'] if kind=='prevention' else 0
        if kind=='rescue':s.set_state([ref['recovery']['end_state'][v.qname()] for v in m.states()])
        config(s,groups,freeze,iso,ach)
        r={'kind':kind,'reference':name,'groups':groups,'freeze_k1':freeze,'ISO_nM':iso,'ACh_nM':ach,'windows':{}}
        report['cases'][label]=r
        try:
            # 12-s windows at 0, 60, 300 and 600 s (endpoints 12,72,312,600).
            for start in (0,60,300,588):
                if s.time()<start:s.run(start-s.time(),log=myokit.LOG_NONE)
                z,q=rec(s,iso,ach);r['windows'][str(start)]=q
            traces[label]=((z[m.time().qname()]-z[m.time().qname()][0]),z[V],z[CA]*1e6)
            np.savez_compressed(a.out/(label+'_endpoint.npz'),**{k:x[::5] for k,x in z.items()})
            if kind=='prevention':
                config(s,groups,freeze,0,0);_,r['acute_recovery']=rec(s,0,0);s.run(276,log=myokit.LOG_NONE);z,r['recovery']=rec(s,0,0)
            r['status']='completed'
        except Exception as e:
            r['status']='failed';r['error']=repr(e);print('FAILED',label,e,flush=True)
        dump(a.out/'causal_summary.json',report)
    rows=[]
    for label,r in report['cases'].items():
        for stage,q in list(r['windows'].items())+([('recovery',r['recovery'])] if 'recovery' in r else []):
            rr=q['ranges'];ss=q['signal_means'];rows.append({'case':label,'stage':stage,'cycles':q['complete_cycles'],'rate_bpm':q['mean'].get('rate_bpm'),'Vm_min':rr[V][0],'Vm_max':rr[V][1],'Ca_min_nM':rr[CA][0]*1e6,'Ca_max_nM':rr[CA][1]*1e6,'cAMP_uM':ss['cAMP.cAMP']*1000,'k1':ss[K1],'PLBp_max':rr['PLBp.PLBp'][1]})
    if rows:
        with (a.out/'causal_comparison.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for kind in ('prevention','rescue'):
        names=[n for n,r in report['cases'].items() if r['kind']==kind and n in traces]
        if not names:continue
        fig,axs=plt.subplots(len(names),2,figsize=(11,2.2*len(names)),squeeze=False)
        for ax,n in zip(axs,names):
            t,v,c=traces[n];ax[0].plot(t,v);ax[1].plot(t,c);ax[0].set_title(n,fontsize=9);ax[0].set_ylabel('Vm (mV)');ax[1].set_ylabel('Ca (nM)')
            for h in ax:h.grid(alpha=.2)
        for h in axs[-1]:h.set_xlabel('Endpoint replay (s)')
        fig.tight_layout();fig.savefig(a.out/(kind+'_traces.png'),dpi=130);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
