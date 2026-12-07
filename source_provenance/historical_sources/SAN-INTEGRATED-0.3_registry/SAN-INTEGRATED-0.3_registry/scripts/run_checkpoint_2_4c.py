"""Focused PLB reconciliation: immutable Linder repository vs Table 6 kPP1.
Requires run_checkpoint_2_4a_v5.py and run_checkpoint_2_2.py. No fitting/clamping.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import myokit, myokit.formats
from run_checkpoint_2_4a_v5 import (SHA,V,CA,MOD,ION,SIG,CUR,EXTRA,repair_interfaces,
    merge_component_connections,repair_units,patch_alpha,split_log_signals,assemble_record)
from run_checkpoint_2_2 import metrics,dump,plt
ISO=MOD+'Iso_cas'; ACH=MOD+'ACh_cas'; KP='PLBp.kPP1'; PLB='PLBp.PLBp'

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cellml',type=Path);ap.add_argument('--baseline',type=Path)
    ap.add_argument('--out',type=Path,default=Path('checkpoint_2_4c_results'))
    ap.add_argument('--check-only',action='store_true');a=ap.parse_args()
    if a.baseline is None:
        good=[]
        for f in Path('.').glob('checkpoint_2_4a_v5_results*/linder_summary.json'):
            try:
                j=json.loads(f.read_text(encoding='utf-8'))
                if j['source_sha256']==SHA and len(j['branches']['extended']['state_after_600s'])==35 and 'refined' in j['branches']['extended']:good.append(f)
            except (OSError,KeyError,ValueError,TypeError):pass
        if len(good)!=1:raise ValueError('Specify --baseline PATH: '+str(good))
        a.baseline=good[0]
    ref=json.loads(a.baseline.read_text(encoding='utf-8'));raw=a.cellml.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=SHA or ref['source_sha256']!=SHA:raise ValueError('Wrong source')
    fixed,_=repair_interfaces(raw);fixed,_=merge_component_connections(fixed);fixed,_=repair_units(fixed)
    if hashlib.sha256(fixed).hexdigest()!=ref['interface_repair']['repaired_sha256']:raise ValueError('Repaired source differs')
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True);path=a.out/'import_repaired.cellml';path.write_bytes(fixed)
    m=myokit.formats.importer('cellml').model(str(path));patch=patch_alpha(m)
    if patch['regularized']!=ref['regularization']['regularized']:raise ValueError('Regularization differs')
    saved=ref['branches']['extended']['state_after_600s'];names=[v.qname() for v in m.states()]
    if len(names)!=35 or set(names)!=set(saved):raise ValueError('State mismatch')
    if m.time().unit()!=myokit.parse_unit('s'):raise ValueError('Expected seconds')
    initial=[saved[n] for n in names];tn=m.time().qname();dn='dot('+V+')'
    for n,v in [(MOD+'ANS',1),(MOD+'ACh',0),(MOD+'Iso_1_uM',0),(ACH,0),(ISO,0)]:
        var=m.get(n);var.set_rhs(myokit.Number(v,var.unit()))
    if not np.isclose(m.get(KP).eval(),23575,rtol=0,atol=1e-9):raise ValueError('Unexpected original kPP1')
    m.validate();m.set_initial_values(initial)
    report={'source_sha256':SHA,'baseline_sha256':hashlib.sha256(a.baseline.read_bytes()).hexdigest(),'paper':'https://doi.org/10.1113/JP287557','parameter':KP,'parameter_unit':str(m.get(KP).unit()),'protocol':{'conditioning_s':600,'adaptation_s':[300,600],'washout_s':300,'record_window_s':12,'no_state_reset_within_intervention':True,'DDR100':'reported only if full 100 ms precedes ascending -40 mV crossing and max dV/dt','DDR50':'same rule for 50 ms'},'variants':{}}
    for label,kp in [('repository',23575),('table_kPP1_only',23850)]:
        mm=m.clone();var=mm.get(KP);var.set_rhs(myokit.Number(kp,var.unit()));mm.validate()
        (a.out/(label+'.mmt')).write_text(mm.code(),encoding='utf-8')
        signals=list(dict.fromkeys([tn,dn]+names+ION+SIG+CUR+EXTRA+['PLBp.k4','PLBp.k5']))
        dynamic,constant=split_log_signals(mm,signals,dn)
        def constants(iso,ach):
            model=mm.clone()
            for n,x in [(ISO,iso),(ACH,ach)]:model.get(n).set_rhs(myokit.Number(x,model.get(n).unit()))
            return {n:float(model.get(n).eval()) for n in constant}
        s=myokit.Simulation(mm,None);s.set_tolerance(abs_tol=1e-9,rel_tol=1e-8);s.set_max_step_size(.001)
        fine=myokit.Simulation(mm,None);fine.set_tolerance(abs_tol=1e-11,rel_tol=1e-10);fine.set_max_step_size(.0001)
        def set_inputs(sim,iso,ach):
            before=np.asarray(sim.state());t=sim.time();sim.set_constant(ISO,iso);sim.set_constant(ACH,ach)
            if not np.array_equal(before,sim.state()) or sim.time()!=t:raise ValueError('State/time discontinuity')
        def record(sim,iso,ach,duration=12,dt=.0001):
            z=assemble_record(sim.run(duration,log=dynamic,log_interval=dt).npview(),dynamic,constants(iso,ach),tn)
            if not all(np.isfinite(x).all() for x in z.values()):raise ValueError('Nonfinite signal')
            if any(z[n].min()<=0 for n in ION+['cAMP.cAMP']):raise ValueError('Nonpositive concentration')
            t=(z[tn]-z[tn][0])*1000;v=z[V];dv=z[dn]/1000;rows,cycles=metrics(t,v,z[CA]*1e6,dv)
            dd50=[];dd100=[];diast=[]
            for r,(lo,hi) in zip(rows,cycles):
                peak=int(np.argmin(abs(t-r['peak_time_ms'])));act=lo+int(np.argmax(dv[lo:peak+1]))
                ix=np.flatnonzero((v[lo:peak]<-40)&(v[lo+1:peak+1]>=-40))
                if not len(ix):continue
                j=lo+int(ix[0]);cross=t[j]+(-40-v[j])*(t[j+1]-t[j])/(v[j+1]-v[j]);diast.append(float(cross-t[lo]));limit=min(cross,t[act])
                for w,arr in [(50,dd50),(100,dd100)]:
                    if t[lo]+w<limit:arr.append(float((np.interp(t[lo]+w,t,v)-v[lo])*1000/w))
            mean={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','DDR100_mV_per_s','rate_bpm') and all(r[k] is not None for r in rows)} if rows else {}
            if 'cycle_length_ms' in mean:mean['rate_bpm']=60000/mean['cycle_length_ms']
            for w,arr in [(50,dd50),(100,dd100)]:mean[f'DDR{w}_mV_per_s']=float(np.mean(arr)) if len(arr)==len(rows) and rows else None
            mean['MDP_to_minus40_ms']=float(np.mean(diast)) if diast else None
            ix=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40))
            out={'mean':mean,'complete_cycles':len(rows),'ascending_crossings':len(ix),'DDR50_valid_cycles':len(dd50),'DDR100_valid_cycles':len(dd100),'ranges':{n:[float(z[n].min()),float(z[n].max())] for n in ION+SIG+CUR+EXTRA+[V,'PLBp.k4','PLBp.k5']},'signal_means':{n:float(z[n].mean()) for n in SIG+EXTRA+['PLBp.k4','PLBp.k5']},'end_state':dict(zip(names,map(float,sim.state())))}
            out['PLB_fraction_in_bounds']=bool(z[PLB].min()>=0 and z[PLB].max()<=1)
            return z,out
        # Preflight input switching and all logging in both variants.
        s.set_state(initial);set_inputs(s,250,0);record(s,250,0,2);set_inputs(s,0,0);record(s,0,0,2)
        if a.check_only:print(label,'compiled recording/washout passed',flush=True);continue
        s.set_state(initial);s.set_time(0);set_inputs(s,0,0);s.run(600,log=myokit.LOG_NONE)
        baseline=s.state();_,base=record(s,0,0);r={'kPP1':kp,'baseline':base,'cases':{}};report['variants'][label]=r
        if label=='repository':
            expected=ref['branches']['extended']['refined']['mean']
            for key,tol in [('rate_bpm',.05),('APD90_ms',.2),('Ca_amplitude_nM',.1)]:
                if abs(base['mean'][key]-expected[key])>tol:raise ValueError('Repository baseline regression failed: '+key)
        for iso in (0,100,250,1000):
            print(label,iso,'nM ISO',flush=True)
            s.set_state(baseline);s.set_time(0);set_inputs(s,0,0);set_inputs(s,iso,0)
            q={};r['cases'][str(iso)]=q
            for prev,stop in [(0,300),(300,600)]:
                s.run(stop-prev-12,log=myokit.LOG_NONE);z,out=record(s,iso,0);q[str(stop)]=out
                np.savez_compressed(a.out/f'{label}_ISO{iso}_{stop}.npz',**z)
            start=s.state();now=s.time();fine.set_state(start);fine.set_time(now);set_inputs(fine,iso,0)
            f,_=record(fine,iso,0,2,.00005)
            cmp=myokit.Simulation(mm,None);cmp.set_tolerance(abs_tol=1e-9,rel_tol=1e-8);cmp.set_max_step_size(.001);cmp.set_state(start);cmp.set_time(now);set_inputs(cmp,iso,0);g,_=record(cmp,iso,0,2)
            if not np.allclose(g[tn],f[tn][::2],atol=1e-9,rtol=0):raise ValueError('Grid mismatch')
            q['refined_check']={'voltage_max_mV':float(np.max(abs(g[V]-f[V][::2]))),'calcium_max_nM':float(np.max(abs(g[CA]-f[CA][::2]))*1e6),'PLB_max_abs':float(np.max(abs(g[PLB]-f[PLB][::2])))}
            set_inputs(s,0,0);s.run(288,log=myokit.LOG_NONE);_,q['recovery']=record(s,0,0)
            for stop in ('300','600'):
                q[stop]['rate_change_percent']=100*(q[stop]['mean']['rate_bpm']/base['mean']['rate_bpm']-1) if 'rate_bpm' in q[stop]['mean'] else None
            dump(a.out/'plb_reconciliation.json',report)
    if a.check_only:return
    fig,ax=plt.subplots(2,2,figsize=(10,7));doses=[0,100,250,1000]
    for label,r in report['variants'].items():
        for stop,ls in [('300','--'),('600','-')]:
            q=[r['cases'][str(x)][stop] for x in doses]
            for aa,vals,y in [(ax[0,0],[x['mean'].get('rate_bpm',np.nan) for x in q],'Frequency (bpm)'),(ax[0,1],[x['signal_means'][PLB] for x in q],'PLBp (raw dimensionless)'),(ax[1,0],[1000*x['signal_means']['cAMP.cAMP'] for x in q],'cAMP (µM)'),(ax[1,1],[x['signal_means']['Ca_intracellular_fluxes.F_PLBp'] for x in q],'SERCA PLB factor')]:
                aa.plot(doses,vals,ls,marker='o',label=f'{label} {stop}s');aa.set_xscale('symlog',linthresh=1);aa.set_ylabel(y);aa.set_xlabel('ISO (nM)');aa.grid(alpha=.2)
    ax[0,1].axhline(1,color='gray',ls=':',label='fraction upper bound');ax[0,1].legend(fontsize=7);ax[0,0].legend(fontsize=7)
    fig.tight_layout();fig.savefig(a.out/'plb_reconciliation.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
