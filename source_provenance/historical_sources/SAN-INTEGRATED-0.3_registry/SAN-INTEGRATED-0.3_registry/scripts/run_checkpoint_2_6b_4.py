"""2.6b.4: ICaL activation-shift sensitivity, with intact Ca->AC feedback.

Diagnostic only: the original model, donor coefficients, and frozen state are
preserved. Scale the *basal-subtracted* activation shift by a dimensionless
gain (0, 0.5, 0.75, or 1). No concentration clamps or automatic rescue.
Requires successful 2.6b.2 and 2.6b.3 results plus existing scripts.
"""
import argparse, csv
from pathlib import Path
import numpy as np
import myokit
from run_checkpoint_2_6b_2 import (
    GROUPS, COMP, configure, phase_stats, make, set_inputs, recorder,
    set_initial, sha, read, dump, CA, V, IONS, RYR, CAL, KACH, ITOT,
    PARTS, OTHER, plt)
from run_checkpoint_2_6b_3_v2 import verify_parent_rhs

PARENT_SHA='bc81a79deb278c043c81851b5b489d4fc06ae01822abbe2194602048b3093ed3'
CAUSAL_SHA='6bb2ded557d850459e748869db24acd6e74348098339f34b22c48ee29bdccc27'
SHIFT='i_CaL_dL_gate.Iso_shift_dL'
PERM='i_CaL.Iso_increase'
GAIN=COMP+'.diagnostic_CaL_shift_gain'
K1='cAMP.k1'

def exact_file(directory, pattern, name, expected):
    paths=[directory/name] if directory else sorted(Path('.').glob(pattern))
    matches=[p for p in paths if p.is_file() and sha(p)==expected]
    if not matches:
        raise ValueError('No exact validated '+name+' among '+str(paths))
    # Identical summaries can exist in multiple directories; require an
    # explicit path in this rare case, since their associated MMT can differ.
    if len(matches)!=1:
        raise ValueError('Multiple identical summaries; specify directory: '+str(matches))
    return matches[0]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--previous',type=Path,help='Successful 2.6b.2 directory')
    p.add_argument('--causal',type=Path,help='Successful 2.6b.3 directory')
    p.add_argument('--out',type=Path,default=Path('checkpoint_2_6b_4_results'))
    p.add_argument('--check-only',action='store_true')
    a=p.parse_args()
    jp=exact_file(a.previous,'checkpoint_2_6b_2_results*/coupling_summary.json',
                  'coupling_summary.json',PARENT_SHA)
    cp=exact_file(a.causal,'checkpoint_2_6b_3_results*/causal_summary.json',
                  'causal_summary.json',CAUSAL_SHA)
    j=read(jp);c=read(cp)
    mp=jp.parent/'SAN_INTEGRATED_0_2_coupling_diagnostic.mmt'
    if sha(mp)!=c['parent_model_sha256'] or c['parent_summary_sha256']!=sha(jp):
        raise ValueError('Parent provenance mismatch')
    if len(c['cases'])!=14 or not all(x['status']=='completed' for x in c['cases'].values()):
        raise ValueError('Need completed causal diagnostic')
    m=myokit.load_model(str(mp));m.validate()
    if len(list(m.states()))!=37 or not j['baseline_regression_pass']:
        raise ValueError('Unexpected parent')
    verification={}
    for x in j['changes']:
        verification[x['target']]=verify_parent_rhs(m,x['target'],x['new'])
    for x in j['transferred']:
        verification[x['destination']]=verify_parent_rhs(m,x['destination'],x['new_rhs'])
    verify_parent_rhs(m,K1,c['change']['old'])
    if len(verification)!=44:raise ValueError('Unexpected registry size')
    set_initial(m,j['baseline']['end_state'])
    old=m.get(SHIFT).rhs().clone()
    before={v.qname():v.rhs().code() for v in m.variables(deep=True)}
    g=m.get(COMP).add_variable('diagnostic_CaL_shift_gain')
    g.set_unit(myokit.units.dimensionless);g.set_rhs(1)
    # The existing disabled-branch legacy switch stays zero in this protocol.
    # Scaling the full signed shift is thus equivalent to scaling only the
    # donor delta in the enabled branch. Preserve its sign and basal offset.
    m.get(SHIFT).set_rhs(myokit.Multiply(myokit.Name(g),old))
    m.validate()
    changed=[n for n,rhs in before.items() if m.get(n).rhs().code()!=rhs]
    if changed!=[SHIFT]:raise ValueError('Unexpected RHS changes '+str(changed))
    extra=list(dict.fromkeys(IONS+RYR+[CA,CAL,KACH,ITOT]+PARTS+OTHER+[SHIFT,PERM]))
    extra=[n for n in extra if not m.get(n).is_constant()]
    def rec(s,iso,ach,duration=12,dt=.0001):
        z,q=recorder(m,s,iso,ach,duration,dt,extra=extra)
        return z,phase_stats(m,z,q)
    def config(s,gain,iso,ach):
        oldstate=np.asarray(s.state());t=s.time()
        configure(s,GROUPS);s.set_constant(GAIN,gain);set_inputs(s,iso,ach)
        if not np.array_equal(oldstate,s.state()) or s.time()!=t:
            raise ValueError('State/time reset')
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True)
    report={'status':'DIAGNOSTIC_ONLY','parent_model_sha256':sha(mp),
            'parent_summary_sha256':sha(jp),'causal_summary_sha256':sha(cp),
            'parent_equation_verification':verification,
            'change':{'target':SHIFT,'old':old.code(),'new':m.get(SHIFT).rhs().code(),
                      'gain':GAIN,'k1_unchanged':True,'production_candidate':False},
            'protocol':{'exposure_s':600,'washout_s':300,'window_s':12,
                        'sampled_bounds_only':True,'all_groups_enabled':True},
            'cases':{}}
    # Preflight from identical initial state: gain=0 must remove the shift;
    # gain=1 must reproduce intact basal activity; test nonzero input logging.
    s=make(m);initial=list(s.state());base={}
    for gain in (0,.5,.75,1):
        s.set_state(initial);s.set_time(0);config(s,gain,0,0)
        z,q=rec(s,0,0,2)
        base[str(gain)]=z
        if gain==0 and np.max(abs(z[SHIFT]))>1e-12:raise ValueError('Gain zero failed')
    ref=base['1']
    errors={}
    for gain,z in base.items():
        errors[gain]={'Vm_mV':float(np.max(abs(z[V]-ref[V]))),
                      'Ca_nM':float(np.max(abs(z[CA]-ref[CA]))*1e6)}
        if errors[gain]['Vm_mV']>.05 or errors[gain]['Ca_nM']>.2:
            raise ValueError('Basal gain regression '+str(errors))
    s.set_state(initial);s.set_time(0);config(s,.5,100,0)
    z,_=rec(s,100,0,2)
    if not np.any(abs(z[SHIFT])>1e-5):raise ValueError('Nonzero shift not exercised')
    report['preflight_basal_gain_errors']=errors
    dump(a.out/'shift_summary.json',report)
    print('Preflight passed: exact parent hashes, 44 equations, basal and nonzero-input recording.',flush=True)
    if a.check_only:return
    jobs=[(1,0,0),(1,250,0)]
    jobs += [(gain,iso,0) for gain in (0,.5,.75) for iso in (10,100,250,1000)]
    traces={}
    for gain,iso,ach in jobs:
        name=f'gain{gain:g}_ISO{iso}'
        print(name,flush=True)
        r={'gain':gain,'ISO_nM':iso,'ACh_nM':ach,'windows':{}}
        report['cases'][name]=r
        try:
            s.set_state(initial);s.set_time(0);config(s,gain,iso,ach)
            for start in (0,60,300,588):
                if s.time()<start:s.run(start-s.time(),log=myokit.LOG_NONE)
                z,q=rec(s,iso,ach);r['windows'][str(start)]=q
            traces[name]=((z[m.time().qname()]-z[m.time().qname()][0]),z[V],z[CA]*1e6)
            np.savez_compressed(a.out/(name+'_adapted.npz'),**{k:x[::5] for k,x in z.items()})
            config(s,gain,0,0);_,r['acute_recovery']=rec(s,0,0)
            s.run(276,log=myokit.LOG_NONE);z,r['recovery']=rec(s,0,0)
            r['all_sampled_PLB_in_bounds']=all(q['PLB_sampled_in_bounds'] for q in
                list(r['windows'].values())+[r['acute_recovery'],r['recovery']])
            r['status']='completed'
        except Exception as e:
            r['status']='failed';r['error']=repr(e);print('FAILED',name,e,flush=True)
            s=make(m)
        dump(a.out/'shift_summary.json',report)
    rows=[]
    for n,r in report['cases'].items():
        for stage,q in list(r['windows'].items())+[(k,r[k]) for k in
                ('acute_recovery','recovery') if k in r]:
            rr=q['ranges'];ss=q['signal_means']
            rows.append({'case':n,'gain':r['gain'],'ISO_nM':r['ISO_nM'],'stage':stage,
                'complete_cycles':q['complete_cycles'],'rate_bpm':q['mean'].get('rate_bpm'),
                'Vm_min_mV':rr[V][0],'Vm_max_mV':rr[V][1],
                'Ca_min_nM':rr[CA][0]*1e6,'Ca_max_nM':rr[CA][1]*1e6,
                'cAMP_uM':ss['cAMP.cAMP']*1000,'k1':ss[K1],
                'PLBp_max':rr['PLBp.PLBp'][1],'shift_min_mV':rr[SHIFT][0],
                'shift_max_mV':rr[SHIFT][1],'permeability_min':rr[PERM][0],
                'permeability_max':rr[PERM][1]})
    if rows:
        with (a.out/'shift_comparison.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    fig,axs=plt.subplots(2,2,figsize=(11,8))
    for gain in (0,.5,.75,1):
        points=sorted([r for r in report['cases'].values() if r['gain']==gain and
                       r['status']=='completed'],key=lambda r:r['ISO_nM'])
        if not points:continue
        x=[r['ISO_nM'] for r in points]
        for ax,stage in [(axs[0,0],'588'),(axs[0,1],'recovery')]:
            q=[r['windows'][stage] if stage=='588' else r[stage] for r in points]
            y=[v['mean'].get('rate_bpm',np.nan) for v in q]
            ax.plot(x,y,'o-',label=f'gain {gain:g}')
            # An x at zero marks a quiescent window, not a complete-cycle rate.
            silent=[xi for xi,v in zip(x,q) if v['ascending_crossings']==0]
            if silent:ax.plot(silent,[0]*len(silent),'x',color=ax.lines[-1].get_color())
        q=[r['windows']['588'] for r in points]
        axs[1,0].plot(x,[v['ranges']['PLBp.PLBp'][1] for v in q],'o-',label=f'gain {gain:g}')
        axs[1,1].plot(x,[v['ranges'][CA][1]*1e6 for v in q],'o-',label=f'gain {gain:g}')
    axs[1,0].axhline(1,color='gray',ls=':')
    for ax,yl in zip(axs.flat,['Adapted rate (bpm)','Recovery rate (bpm)','PLBp maximum','Peak cytosolic Ca (nM)']):
        ax.set_xscale('symlog',linthresh=1);ax.set_xlabel('ISO exposure (nM)')
        ax.set_ylabel(yl);ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.suptitle('Shift sensitivity; x at zero = no ascending crossings')
    fig.tight_layout();fig.savefig(a.out/'shift_dependence.png',dpi=150);plt.close(fig)
    names=[n for n,r in report['cases'].items() if n in traces and r['ISO_nM'] in (250,1000)]
    if names:
        fig,axs=plt.subplots(len(names),2,figsize=(11,2.1*len(names)),squeeze=False)
        for ax,n in zip(axs,names):
            t,v,ca=traces[n]
            ax[0].plot(t,v);ax[1].plot(t,ca)
            ax[0].set_title(n,fontsize=9);ax[0].set_ylabel('Vm (mV)');ax[1].set_ylabel('Ca (nM)')
            for h in ax:
                h.ticklabel_format(axis='y',style='plain',useOffset=False)
                h.grid(alpha=.2)
        for h in axs[-1]:h.set_xlabel('Late exposure (s)')
        fig.tight_layout();fig.savefig(a.out/'shift_traces.png',dpi=130);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)

if __name__=='__main__':main()
