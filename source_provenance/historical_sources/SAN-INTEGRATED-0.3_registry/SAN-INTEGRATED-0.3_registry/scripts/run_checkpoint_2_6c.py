"""2.6c: functional validation of a fixed 0.5 ICaL-shift SAN candidate.
Requires successful 2.6b.2 and 2.6b.4 summaries and earlier helper scripts.
No parameter optimization, state reset within a protocol, or forced pacing.
The gain is an explicitly provisional model-integration assumption.
"""
import argparse, csv, traceback
from pathlib import Path
import numpy as np
import myokit
from run_checkpoint_2_6b_2 import (GROUPS, COMP, configure, phase_stats, make,
    set_inputs, recorder, set_initial, sha, read, dump, CA, V, IONS, RYR,
    CAL, KACH, ITOT, PARTS, OTHER, plt, literal, ACH, ISO, NEW_ISO, NEW_ACH)
from run_checkpoint_2_6b_3_v2 import verify_parent_rhs
from run_checkpoint_2_6b_4 import exact_file, PARENT_SHA, SHIFT, PERM, K1

SHIFT_SHA='2a3fcc4edaa51d435f94861de6253ed1b6090b62c5e468f955470146fe5cd99f'
GAIN=.5
BASE={'Ionic_values.Ko':5.4,'Ionic_values.Cao':1.8,'Ionic_values.Nao':140.}
PLB='PLBp.PLBp'

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--previous',type=Path)
    p.add_argument('--shift',type=Path)
    p.add_argument('--out',type=Path,default=Path('checkpoint_2_6c_results'))
    p.add_argument('--check-only',action='store_true')
    a=p.parse_args()
    jp=exact_file(a.previous,'checkpoint_2_6b_2_results*/coupling_summary.json','coupling_summary.json',PARENT_SHA)
    sp=exact_file(a.shift,'checkpoint_2_6b_4_results*/shift_summary.json','shift_summary.json',SHIFT_SHA)
    j,h=read(jp),read(sp)
    mp=jp.parent/'SAN_INTEGRATED_0_2_coupling_diagnostic.mmt'
    if sha(mp)!=h['parent_model_sha256'] or sha(jp)!=h['parent_summary_sha256']:
        raise ValueError('Parent lineage mismatch')
    if len(h['cases'])!=14 or not all(c['status']=='completed' for c in h['cases'].values()):
        raise ValueError('Incomplete shift scan')
    if not h['change']['k1_unchanged'] or not j['baseline_regression_pass']:
        raise ValueError('Missing parent validation')
    for iso in (10,100,250,1000):
        c=h['cases'][f'gain0.5_ISO{iso}']
        if not c['all_sampled_PLB_in_bounds'] or not c['recovery']['complete_cycles']:
            raise ValueError('Candidate did not pass shift scan')
    m=myokit.load_model(str(mp));m.validate()
    if len(list(m.states()))!=37 or m.binding('pace') is not None:
        raise ValueError('Unexpected parent state count or pacing')
    checked={}
    for x in j['changes']:checked[x['target']]=verify_parent_rhs(m,x['target'],x['new'])
    for x in j['transferred']:checked[x['destination']]=verify_parent_rhs(m,x['destination'],x['new_rhs'])
    if len(checked)!=44:raise ValueError('Unexpected parent registry')
    verify_parent_rhs(m,SHIFT,h['change']['old'])
    for n,x in BASE.items():
        if not m.get(n).is_literal() or abs(m.get(n).eval()-x)>1e-10:raise ValueError('Unexpected bath '+n)
    for n in (ACH,ISO,NEW_ISO,NEW_ACH):
        if m.get(n).eval()!=0:raise ValueError('Unexpected basal input '+n)
    set_initial(m,j['baseline']['end_state'])
    old=m.get(SHIFT).rhs().clone();oldk1=m.get(K1).rhs().code()
    # Fixed gain, algebraically identical to the tested diagnostic at 0.5.
    m.get(SHIFT).set_rhs(myokit.Multiply(myokit.Number(GAIN,myokit.units.dimensionless),old))
    for g in GROUPS:literal(m,COMP+'.enable_'+g,1)
    m.validate()
    if m.get(K1).rhs().code()!=oldk1:raise ValueError('Ca-AC feedback modified')
    initial=m.initial_values(as_floats=True)
    extra=list(dict.fromkeys(IONS+RYR+[CA,CAL,KACH,ITOT]+PARTS+OTHER+[SHIFT,PERM]))
    extra=[n for n in extra if not m.get(n).is_constant()]
    tn=m.time().qname()
    def bath(**kw):
        out=dict(BASE)
        for k,v in kw.items():out['Ionic_values.'+k]=v
        return out
    def switch(s,iso,ach,b):
        x=np.asarray(s.state());t=s.time()
        for n,v in b.items():s.set_constant(n,v)
        set_inputs(s,iso,ach)
        if not np.array_equal(x,s.state()) or s.time()!=t:raise ValueError('State/time reset')
    def rec(s,iso,ach,b,duration=12,dt=.0001):
        # The helper reconstructs algebraic constants from the supplied model;
        # use a clone with the exact active bath to avoid stale values.
        mm=m.clone()
        for n,v in b.items():literal(mm,n,v)
        z,q=recorder(mm,s,iso,ach,duration,dt,extra=extra)
        return z,phase_stats(mm,z,q)
    def monitor(s,duration):
        if duration<=1e-8:return None
        names=list(dict.fromkeys([tn,V,PLB,'cAMP.cAMP']+IONS))
        z=s.run(duration,log=names,log_interval=.01).npview()
        rr={n:[float(np.min(z[n])),float(np.max(z[n]))] for n in names if n!=tn}
        if not all(np.isfinite(z[n]).all() for n in names):raise ValueError('Nonfinite monitoring sample')
        if any(rr[n][0]<=0 for n in IONS+['cAMP.cAMP']):raise ValueError('Nonpositive concentration')
        return rr
    def stage(s,iso,ach,b,duration):
        switch(s,iso,ach,b);start=s.time();z,acute=rec(s,iso,ach,b)
        middle=monitor(s,start+duration-12-s.time())
        z,late=rec(s,iso,ach,b)
        r={'ISO_nM':iso,'ACh_nM':ach,'bath_mM':b,'duration_s':duration,
           'acute':acute,'late':late,'middle_ranges_10ms':middle}
        lo=[acute['ranges'][PLB][0],late['ranges'][PLB][0]]
        hi=[acute['ranges'][PLB][1],late['ranges'][PLB][1]]
        if middle:lo.append(middle[PLB][0]);hi.append(middle[PLB][1])
        r['sampled_PLB_range']=[min(lo),max(hi)]
        r['sampled_PLB_in_bounds']=min(lo)>=0 and max(hi)<=1
        return z,r
    def replay(s,iso,ach,b):
        logs=[]
        for fine in (False,True):
            ss=make(m,fine);ss.set_state(s.state());ss.set_time(s.time());switch(ss,iso,ach,b)
            z,_=rec(ss,iso,ach,b,2,.00005 if fine else .0001);logs.append(z)
        g,f=logs
        if len(g[tn])!=len(f[tn][::2]) or not np.allclose(g[tn],f[tn][::2],atol=1e-9,rtol=0):
            raise ValueError('Solver replay grid mismatch')
        return {'Vm_mV':float(np.max(abs(g[V]-f[V][::2]))),
                'Ca_nM':float(np.max(abs(g[CA]-f[CA][::2]))*1e6),
                'PLB':float(np.max(abs(g[PLB]-f[PLB][::2])))}
    # Verify the basal trajectory and actual nonzero-input recording first.
    s=make(m);switch(s,0,0,BASE);_,b=rec(s,0,0,BASE)
    ref=h['cases']['gain1_ISO0']['windows']['588']['mean']
    limits={'rate_bpm':.06,'APD90_ms':.2,'Ca_amplitude_nM':.2,'MDP_mV':.02}
    errors={k:abs(b['mean'][k]-ref[k]) for k in limits}
    if any(errors[k]>limits[k] for k in limits):raise ValueError('Basal regression '+str(errors))
    switch(s,100,100,bath(Ko=7));rec(s,100,100,bath(Ko=7),2)
    print('Preflight passed: basal regression, mixed input, bath switch and logging.',flush=True)
    if a.check_only:return
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True)
    modelpath=a.out/'SAN_INTEGRATED_0_3_candidate.mmt';modelpath.write_text(m.code(),encoding='utf-8')
    report={'status':'PROVISIONAL_CANDIDATE_VALIDATION','parent_sha256':sha(mp),'parent_summary_sha256':sha(jp),
       'shift_summary_sha256':sha(sp),'candidate_sha256':sha(modelpath),'verified_parent_equations':checked,
       'change':{'target':SHIFT,'old':old.code(),'new':m.get(SHIFT).rhs().code(),'gain':GAIN,
                 'k1_unchanged':True,'all_groups_default_enabled':True},'basal_regression_errors':errors,
       'baseline':b,'protocol':{'exposure_s':600,'washout_s':300,'record_s':12,'middle_sample_s':.01,
          'no_state_reset_within_branch':True,'bath_note':'Idealized independent bath changes; no osmotic compensation. Stress tests, not clinical thresholds.'},'cases':{}}
    jobs=[('control',0,0,BASE),('ISO100',100,0,BASE),('ISO1000',1000,0,BASE),
          ('ACh10',0,10,BASE),('ACh100',0,100,BASE),('ACh1000',0,1000,BASE),
          ('combined10_100',10,100,BASE),('combined100_100',100,100,BASE),
          ('K3.5',0,0,bath(Ko=3.5)),('K7',0,0,bath(Ko=7)),
          ('Ca1.2',0,0,bath(Cao=1.2)),('Ca2.4',0,0,bath(Cao=2.4)),
          ('ISO100_K7',100,0,bath(Ko=7)),('ISO100_Ca1.2',100,0,bath(Cao=1.2))]
    traces={}
    for name,iso,ach,ba in jobs:
        print(name,flush=True);r={'status':'running'};report['cases'][name]=r
        try:
            s.set_state(initial);s.set_time(0)
            z,r['exposure']=stage(s,iso,ach,ba,600)
            traces[name]=(z[tn]-z[tn][0],z[V],z[CA]*1e6)
            np.savez_compressed(a.out/(name+'_adapted.npz'),**{k:x[::5] for k,x in z.items()})
            if name in ('control','ISO1000','ACh100','combined100_100','ISO100_K7','ISO100_Ca1.2'):
                r['solver_replay']=replay(s,iso,ach,ba)
            _,r['recovery']=stage(s,0,0,BASE,300)
            r['recovery_errors']={k:abs(r['recovery']['late']['mean'][k]-ref[k]) for k in limits if k in r['recovery']['late']['mean']}
            r['recovery_pass']=len(r['recovery_errors'])==len(limits) and all(r['recovery_errors'][k]<=limits[k] for k in limits)
            if name in ('ISO100','ISO1000'):
                prev=h['cases']['gain0.5_'+name]['windows']['588']['mean']
                r['shift_scan_regression']={k:abs(r['exposure']['late']['mean'][k]-prev[k]) for k in limits if k in r['exposure']['late']['mean']}
            r['status']='completed'
        except Exception as e:
            r.update(status='failed',error=repr(e),traceback=traceback.format_exc());print('FAILED',name,e,flush=True);s=make(m)
        dump(a.out/'validation_summary.json',report)
    # One continuous sequential trajectory: no independent restart between stages.
    r={'status':'running','stages':{}};report['sequence']=r
    try:
        s=make(m);s.set_state(initial);s.set_time(0)
        for name,iso,ach,dur in [('baseline',0,0,60),('ISO1000',1000,0,300),('ACh100',0,100,300),('ISO100',100,0,300),('washout',0,0,300)]:
            print('sequence',name,flush=True);z,q=stage(s,iso,ach,BASE,dur);r['stages'][name]=q
            np.savez_compressed(a.out/('sequence_'+name+'.npz'),**{k:x[::5] for k,x in z.items()})
            dump(a.out/'validation_summary.json',report)
        r['status']='completed'
    except Exception as e:r.update(status='failed',error=repr(e),traceback=traceback.format_exc())
    dump(a.out/'validation_summary.json',report)
    fig,axs=plt.subplots(3,1,figsize=(13,10),sharex=True);names=list(report['cases'])
    for ax,k in zip(axs,('rate_bpm','APD90_ms','Ca_amplitude_nM')):
        for st in ('exposure','recovery'):
            y=[report['cases'][n].get(st,{}).get('late',{}).get('mean',{}).get(k,np.nan) for n in names]
            ax.plot(range(len(names)),y,'o',label=st);ax.set_ylabel(k);ax.legend();ax.grid(alpha=.2)
    axs[-1].set_xticks(range(len(names)),names,rotation=45,ha='right');fig.tight_layout();fig.savefig(a.out/'validation_dependence.png',dpi=150);plt.close(fig)
    if traces:
        fig,axs=plt.subplots(len(traces),2,figsize=(12,2*len(traces)),squeeze=False)
        for row,(name,(t,v,c)) in enumerate(traces.items()):
            for ax,y,yl in zip(axs[row],(v,c),('Vm (mV)','Ca (nM)')):
                ax.plot(t,y);ax.set_ylabel(yl);ax.set_title(name);ax.grid(alpha=.2)
        fig.tight_layout();fig.savefig(a.out/'validation_traces.png',dpi=130);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
