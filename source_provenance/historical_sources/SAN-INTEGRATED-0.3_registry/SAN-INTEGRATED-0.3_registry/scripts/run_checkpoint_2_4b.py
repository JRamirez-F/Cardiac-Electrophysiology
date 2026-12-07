"""2.4b: graded autonomic signaling in the independently validated Linder model.
Requires run_checkpoint_2_4a_v5.py and run_checkpoint_2_2.py in this directory.
Use original CellML and successful 2.4a summary. No Loewe equations or new fitting.
"""
import argparse, hashlib, json, csv
from pathlib import Path
import numpy as np
import myokit
import myokit.formats
from run_checkpoint_2_4a_v5 import (SHA,V,CA,MOD,ION,SIG,CUR,EXTRA,repair_interfaces,
    merge_component_connections,repair_units,patch_alpha,split_log_signals,assemble_record)
from run_checkpoint_2_2 import metrics,dump,plt

ISO=MOD+'Iso_cas'; ACH=MOD+'ACh_cas'
TARGET={10:51.4,100:152.7,250:193.2,1000:196.2}
CASES=[('control',0,0)]+[(f'ISO_{x:g}',x,0) for x in (2.5,10,25,100,250,1000)]+[(f'ACh_{x:g}',0,x) for x in (1,10,30,100,300,1000)]+[('combined_10_100',10,100),('combined_100_100',100,100)]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cellml',type=Path);p.add_argument('--baseline',type=Path,default=Path('checkpoint_2_4a_v5_results/linder_summary.json'))
    p.add_argument('--out',type=Path,default=Path('checkpoint_2_4b_results'))
    p.add_argument('--adapt',type=float,default=300);p.add_argument('--recovery',type=float,default=300)
    p.add_argument('--check-only',action='store_true');a=p.parse_args()
    if a.adapt<72 or a.recovery<60:raise ValueError('Adaptation must be at least 72 s; recovery at least 60 s')
    def complete_baseline(f):
        try:
            j=json.loads(f.read_text(encoding='utf-8'));b=j['branches']['extended']
            return j['source_sha256']==SHA and 'refined' in b and len(b['state_after_600s'])==35
        except (OSError,KeyError,ValueError,TypeError):return False
    if not complete_baseline(a.baseline):
        candidates=sorted(Path('.').glob('checkpoint_2_4a_v5_results*/linder_summary.json'))
        good=[f for f in candidates if complete_baseline(f)]
        if len(good)!=1:raise ValueError('Specify --baseline PATH for the successful 2.4a linder_summary.json: '+str(good))
        a.baseline=good[0]
    ref=json.loads(a.baseline.read_text(encoding='utf-8')); raw=a.cellml.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=SHA or ref['source_sha256']!=SHA:raise ValueError('Unexpected source hash')
    b=ref['branches']['extended']; expected=b['refined']['mean']; saved=b['state_after_600s']
    fixed,_=repair_interfaces(raw);fixed,_=merge_component_connections(fixed);fixed,_=repair_units(fixed)
    if hashlib.sha256(fixed).hexdigest()!=ref['interface_repair']['repaired_sha256']:raise ValueError('Repaired source differs from 2.4a')
    root=a.out; i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True); path=a.out/'Linder_2025_import_repaired.cellml';path.write_bytes(fixed)
    m=myokit.formats.importer('cellml').model(str(path));patch=patch_alpha(m)
    if patch['regularized']!=ref['regularization']['regularized']:raise ValueError('Regularized equation mismatch')
    names=[v.qname() for v in m.states()];tn=m.time().qname();dn='dot('+V+')'
    if len(names)!=35 or set(names)!=set(saved):raise ValueError('State mismatch')
    if m.time().unit()!=myokit.parse_unit('s'):raise ValueError('Expected seconds')
    state=[saved[n] for n in names]
    for n,v in [(MOD+'ANS',1),(MOD+'ACh',0),(MOD+'Iso_1_uM',0),(ACH,0),(ISO,0)]:
        var=m.get(n);var.set_rhs(myokit.Number(v,var.unit()))
    m.validate();m.set_initial_values(state)
    (a.out/'extended_reference.mmt').write_text(m.code(),encoding='utf-8')
    available={v.qname() for v in m.variables(deep=True)};ion=[n for n in ION if n in available]
    signals=list(dict.fromkeys([tn,dn]+names+ion+SIG+CUR+EXTRA))
    dynamic,constant=split_log_signals(m,signals,dn)
    # The only constant in the prior recording was Ki, unaffected by agonists.
    def constants(iso,ach):
        mm=m.clone()
        for n,x in [(ISO,iso),(ACH,ach)]:mm.get(n).set_rhs(myokit.Number(x,mm.get(n).unit()))
        return {n:float(mm.get(n).eval()) for n in constant}
    s=myokit.Simulation(m,None);s.set_tolerance(abs_tol=1e-9,rel_tol=1e-8);s.set_max_step_size(.001)
    fine=myokit.Simulation(m,None);fine.set_tolerance(abs_tol=1e-11,rel_tol=1e-10);fine.set_max_step_size(.0001)
    def set_inputs(sim,iso,ach):
        before=np.asarray(sim.state(),float);t=sim.time();sim.set_constant(ISO,iso);sim.set_constant(ACH,ach)
        jump=float(np.max(np.abs(np.asarray(sim.state())-before)))
        if jump!=0 or sim.time()!=t:raise ValueError('State or time reset during intervention')
        return jump
    def record(sim,duration,iso,ach,dt=.0001):
        z=assemble_record(sim.run(duration,log=dynamic,log_interval=dt).npview(),dynamic,constants(iso,ach),tn)
        if not all(np.isfinite(x).all() for x in z.values()):raise ValueError('Nonfinite recorded signals')
        if any(z[n].min()<=0 for n in ion+['cAMP.cAMP']):raise ValueError('Nonpositive concentration')
        t=(z[tn]-z[tn][0])*1000;v=z[V];rows,_=metrics(t,v,z[CA]*1e6,z[dn]/1000)
        mean={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','rate_bpm') and all(r[k] is not None for r in rows)} if rows else {}
        if 'cycle_length_ms' in mean:mean['rate_bpm']=60000/mean['cycle_length_ms']
        ix=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));times=[];phase=[]
        for i in ix:
            f=(-40-v[i])/(v[i+1]-v[i]);times.append(float(t[i]+f*(t[i+1]-t[i])))
            phase.append({n:float(z[n][i]+f*(z[n][i+1]-z[n][i])) for n in names})
        r={'mean':mean,'cycles':rows,'phase_crossings':len(ix),'crossing_times_ms':times,
           'phase_delta_last_two':{n:phase[-1][n]-phase[-2][n] for n in names} if len(phase)>1 else None,
           'ranges':{n:[float(z[n].min()),float(z[n].max())] for n in ion+SIG+CUR+EXTRA+[V]},
           'signal_means':{n:float(z[n].mean()) for n in SIG+EXTRA},'end_state':dict(zip(names,map(float,sim.state()))),
           'classification':'periodic_metrics_available' if rows else ('no_ascending_minus40_crossings' if not len(ix) else 'insufficient_complete_positive_peak_cycles')}
        return z,r
    def begin(sim,iso=0,ach=0):
        sim.set_state(state);sim.set_time(0);set_inputs(sim,iso,ach)
    begin(fine);fine.set_time(600);_,q=record(fine,12,0,0,.00005)
    delta={k:q['mean'][k]-expected[k] for k in ('cycle_length_ms','APD90_ms','MDP_mV','Ca_amplitude_nM','rate_bpm')}
    if any(abs(delta[k])>lim for k,lim in [('cycle_length_ms',.2),('APD90_ms',.2),('MDP_mV',.01),('Ca_amplitude_nM',.1),('rate_bpm',.05)]):raise ValueError('Baseline regression failed: '+str(delta))
    print('Frozen extended baseline regression passed:',delta,flush=True)
    # Test each input, logging and restoration before long experiments.
    for iso,ach in [(10,0),(0,100),(10,100)]:
        begin(s);set_inputs(s,iso,ach);record(s,2,iso,ach);set_inputs(s,0,0);record(s,2,0,0)
    print('Compiled intervention and washout recording passed.',flush=True)
    report={'profile':'SAN-LINDER-2025-REF-CANDIDATE','source_sha256':SHA,'baseline_summary_sha256':hashlib.sha256(a.baseline.read_bytes()).hexdigest(),
        'baseline_regression_delta':delta,'baseline_rate_bpm':expected['rate_bpm'],'protocol':{'adapt_s':a.adapt,'recovery_s':a.recovery,'acute_window_s':20,'late_window_s':12,'intermediate_window_ends_s':60,'standard_log_step_s':.0001,'refined_log_step_s':.00005,'independent_branch_start':True,'no_resets_within_branch':True},'published_ISO_rate_increase_percent':TARGET,'source':'https://doi.org/10.1113/JP287557','branches':{}}
    dump(a.out/'autonomic_summary.json',report)
    if a.check_only:return
    plot_traces={}
    for label,iso,ach in CASES:
        print('Running',label,flush=True);r={'ISO_nM':iso,'ACh_nM':ach,'status':'running'};report['branches'][label]=r
        try:
            begin(s);r['onset_state_jump']=set_inputs(s,iso,ach)
            z,q=record(s,20,iso,ach);r['acute']=q
            np.savez_compressed(a.out/(label+'_acute.npz'),**z)
            s.run(28,log=myokit.LOG_NONE);_,q=record(s,12,iso,ach);r['at_60s']=q
            # Late recording ends exactly at adaptation target; no reset before washout.
            if a.adapt>72:s.run(a.adapt-72,log=myokit.LOG_NONE)
            z,q=record(s,12,iso,ach)
            r['adapted']=q;r['actual_adapt_s']=s.time()
            np.savez_compressed(a.out/(label+'_adapted.npz'),**z);plot_traces[label]={n:z[n][::5] for n in [tn,V,CA]+SIG}
            if label in ('control','ISO_1000','ACh_1000','combined_100_100'):
                # Independent refined replay from adapted endpoint, not a perturbation of the ongoing branch.
                start=s.state();fine.set_state(start);fine.set_time(s.time());set_inputs(fine,iso,ach)
                fs,fr=record(fine,2,iso,ach,.00005)
                # Standard comparison uses a separate simulation, never advances primary branch.
                cmp=myokit.Simulation(m,None);cmp.set_tolerance(abs_tol=1e-9,rel_tol=1e-8);cmp.set_max_step_size(.001);cmp.set_state(start);cmp.set_time(s.time());set_inputs(cmp,iso,ach)
                st,_=record(cmp,2,iso,ach)
                if not np.allclose(st[tn],fs[tn][::2],rtol=0,atol=1e-9):raise ValueError('Refined comparison grid mismatch')
                r['refined_check']={'voltage_max_mV':float(np.max(np.abs(st[V]-fs[V][::2]))),'calcium_max_nM':float(np.max(np.abs(st[CA]-fs[CA][::2]))*1e6)}
            r['washout_state_jump']=set_inputs(s,0,0);z,q=record(s,20,0,0);r['acute_recovery']=q
            np.savez_compressed(a.out/(label+'_acute_recovery.npz'),**z)
            s.run(a.recovery-32,log=myokit.LOG_NONE);z,q=record(s,12,0,0);r['recovery']=q
            rate=r['adapted']['mean'].get('rate_bpm');r['rate_change_percent_vs_frozen']=None if rate is None else 100*(rate/expected['rate_bpm']-1)
            if rate is not None and ach==0 and iso in TARGET:r['published_rate_change_error_pp']=r['rate_change_percent_vs_frozen']-TARGET[iso]
            r['status']='completed'
            print(label,'adapted',r['adapted']['mean'],'recovery',r['recovery']['mean'].get('rate_bpm'),flush=True)
        except Exception as e:
            r['status']='failed';r['error']=type(e).__name__+': '+str(e);print(label,r['error'],flush=True)
        dump(a.out/'autonomic_summary.json',report)
    fields=['branch','ISO_nM','ACh_nM','status','phase','rate_bpm','cycle_length_ms','APD90_ms','MDP_mV','DDR100_mV_per_s','Ca_amplitude_nM','cAMP_uM','PKA','PLBp','classification']
    with (a.out/'autonomic_comparison.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for label,r in report['branches'].items():
            for phase in ('acute','at_60s','adapted','acute_recovery','recovery'):
                if phase not in r:continue
                q=r[phase];d={k:q['mean'].get(k) for k in fields if k in q['mean']}
                d.update(branch=label,ISO_nM=r['ISO_nM'],ACh_nM=r['ACh_nM'],status=r['status'],phase=phase,cAMP_uM=1000*q['signal_means'][SIG[0]],PKA=q['signal_means'][SIG[1]],PLBp=q['signal_means'][SIG[2]],classification=q['classification']);w.writerow(d)
    fig,ax=plt.subplots(4,2,figsize=(12,12));groups=[('rate_bpm','Frequency (bpm)'),('APD90_ms','APD90 (ms)'),('cAMP_uM','cAMP (µM)'),('PLBp','PLB phosphorylated fraction')]
    for col,kind in enumerate(('ISO','ACh')):
        rr=[r for r in report['branches'].values() if r['status']=='completed' and r['ACh_nM' if kind=='ISO' else 'ISO_nM']==0]
        rr.sort(key=lambda r:r[kind+'_nM']);x=[r[kind+'_nM'] for r in rr]
        for i,(k,y) in enumerate(groups):
            for ph in ('acute','at_60s','adapted','recovery'):
                vals=[]
                for r in rr:
                    q=r[ph];val=q['signal_means'][SIG[0]]*1000 if k=='cAMP_uM' else q['signal_means'][SIG[2]] if k=='PLBp' else q['mean'].get(k,np.nan);vals.append(val)
                ax[i,col].plot(x,vals,'o-',label=ph)
            ax[i,col].set_xscale('symlog',linthresh=1);ax[i,col].set_ylabel(y);ax[i,col].grid(alpha=.2);ax[i,col].ticklabel_format(axis='y',useOffset=False,style='plain');ax[i,col].legend(fontsize=8)
            if k=='PLBp':ax[i,col].set_ylim(0,1)
        ax[-1,col].set_xlabel(kind+' (nM)')
    fig.tight_layout();fig.savefig(a.out/'autonomic_dependence.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(5,2,figsize=(12,13),sharex=True)
    for col,labels in enumerate([['control','ISO_10','ISO_100','ISO_1000'],['control','ACh_10','ACh_100','ACh_1000','combined_10_100']]):
        for label in labels:
            if label not in plot_traces:continue
            z=plot_traces[label];t=(z[tn]-z[tn][0])*1000;ix=t<6000
            for i,(n,scale,yl) in enumerate([(V,1,'Vm (mV)'),(CA,1e6,'Ca (nM)'),(SIG[0],1000,'cAMP (µM)'),(SIG[1],1,'PKA (model units)'),(SIG[2],1,'PLB fraction')]):
                aa=ax[i,col];aa.plot(t[ix],z[n][ix]*scale,label=label,lw=1);aa.set_ylabel(yl);aa.grid(alpha=.2);aa.ticklabel_format(axis='y',useOffset=False,style='plain')
                if n==SIG[2]:aa.set_ylim(0,1)
                elif n in SIG:aa.set_ylim(bottom=0)
        ax[0,col].legend(fontsize=8);ax[-1,col].set_xlabel('Adapted time (ms; phases not aligned)')
    fig.tight_layout();fig.savefig(a.out/'autonomic_traces.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
