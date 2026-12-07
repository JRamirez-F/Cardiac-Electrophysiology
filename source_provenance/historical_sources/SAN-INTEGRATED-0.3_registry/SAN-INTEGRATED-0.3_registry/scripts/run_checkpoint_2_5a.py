"""2.5a: calcium dependence and sympathetic compensation in Linder Table-6 candidate.
Requires the successful 2.4c results and scripts 2_4a_v5, 2_2. No fitting or clamps.
All concentrations are bath concentrations; ISO/ACh inputs are native nM.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import myokit, myokit.formats
from run_checkpoint_2_4a_v5 import (SHA,V,CA,MOD,ION,SIG,CUR,EXTRA,repair_interfaces,
    merge_component_connections,repair_units,patch_alpha,split_log_signals,assemble_record)
from run_checkpoint_2_2 import metrics,dump,plt
ISO=MOD+'Iso_cas'; ACH=MOD+'ACh_cas'; CAO='Ionic_values.Cao'; KP='PLBp.kPP1'; PLB=SIG[2]
CASES=[(f'Ca_{x:g}',x,0,0) for x in (.6,.8,1.,1.2,1.4,1.6,1.8,2.4,3.)]+[
 ('comp_1.2',1.2,9.6,0),('comp_0.6',.6,43.6,0),('stress_lowCa',.6,1000,0),
 ('stress_highCa',3.,1000,0),('ACh_10',1.8,0,10),('ACh_100',1.8,0,100)]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def locate(pattern,explicit):
    if explicit is not None:return explicit
    files=sorted(Path('.').glob(pattern))
    if len(files)!=1:raise ValueError('Specify explicit path; candidates: '+str(files))
    return files[0]
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('cellml',type=Path)
    ap.add_argument('--reconciliation',type=Path);ap.add_argument('--baseline',type=Path)
    ap.add_argument('--out',type=Path,default=Path('checkpoint_2_5a_results'));ap.add_argument('--check-only',action='store_true');a=ap.parse_args()
    a.reconciliation=locate('checkpoint_2_4c_results*/plb_reconciliation.json',a.reconciliation)
    rec=json.loads(a.reconciliation.read_text(encoding='utf-8'))
    if a.baseline is None:
        candidates=[p for p in Path('.').glob('checkpoint_2_4a_v5_results*/linder_summary.json') if sha(p)==rec['baseline_sha256']]
        if len(candidates)!=1:raise ValueError('Specify --baseline PATH; matching candidates: '+str(candidates))
        a.baseline=candidates[0]
    ref=json.loads(a.baseline.read_text(encoding='utf-8'));raw=a.cellml.read_bytes()
    if sha(a.cellml)!=SHA or rec['source_sha256']!=SHA or ref['source_sha256']!=SHA or sha(a.baseline)!=rec['baseline_sha256']:raise ValueError('Source or baseline mismatch')
    candidate=rec['variants']['table_kPP1_only'];saved=candidate['baseline']['end_state']
    if candidate['kPP1']!=23850 or not candidate['baseline']['PLB_fraction_in_bounds'] or not all(c['600']['PLB_fraction_in_bounds'] for c in candidate['cases'].values()):raise ValueError('Incomplete 2.4c candidate')
    fixed,_=repair_interfaces(raw);fixed,_=merge_component_connections(fixed);fixed,_=repair_units(fixed)
    if hashlib.sha256(fixed).hexdigest()!=ref['interface_repair']['repaired_sha256']:raise ValueError('Repaired source differs')
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True);p=a.out/'import_repaired.cellml';p.write_bytes(fixed)
    m=myokit.formats.importer('cellml').model(str(p));patch=patch_alpha(m)
    if patch['regularized']!=ref['regularization']['regularized']:raise ValueError('Regularization mismatch')
    names=[v.qname() for v in m.states()];tn=m.time().qname();dn='dot('+V+')'
    if len(names)!=35 or set(names)!=set(saved) or m.time().unit()!=myokit.parse_unit('s'):raise ValueError('State/time mismatch')
    if m.get(CAO).eval()!=1.8 or m.get(KP).eval()!=23575:raise ValueError('Unexpected baseline coefficient')
    for n,x in [(MOD+'ANS',1),(MOD+'ACh',0),(MOD+'Iso_1_uM',0),(ACH,0),(ISO,0),(KP,23850)]:
        var=m.get(n);var.set_rhs(myokit.Number(x,var.unit()))
    state=[saved[n] for n in names];m.set_initial_values(state);m.validate()
    (a.out/'table6_candidate.mmt').write_text(m.code(),encoding='utf-8')
    signals=list(dict.fromkeys([tn,dn]+names+ION+SIG+CUR+EXTRA+[CAO,'PLBp.k4','PLBp.k5']))
    dyn,const=split_log_signals(m,signals,dn)
    def sim(fine=False):
        s=myokit.Simulation(m,None);s.set_tolerance(abs_tol=1e-11 if fine else 1e-9,rel_tol=1e-10 if fine else 1e-8);s.set_max_step_size(.0001 if fine else .001);return s
    def switch(s,inputs):
        before=np.asarray(s.state());t=s.time()
        for n,x in zip((CAO,ISO,ACH),inputs):s.set_constant(n,x)
        if not np.array_equal(before,s.state()) or s.time()!=t:raise ValueError('State/time discontinuity')
    def record(s,duration,inputs,dt):
        mm=m.clone()
        for n,x in zip((CAO,ISO,ACH),inputs):mm.get(n).set_rhs(myokit.Number(x,mm.get(n).unit()))
        z=assemble_record(s.run(duration,log=dyn,log_interval=dt).npview(),dyn,{n:float(mm.get(n).eval()) for n in const},tn)
        if not all(np.isfinite(x).all() for x in z.values()):raise ValueError('Nonfinite signal')
        if any(z[n].min()<=0 for n in ION+[SIG[0]]):raise ValueError('Nonpositive concentration')
        return z
    def summarize(z,duration):
        t=(z[tn]-z[tn][0])*1000;v=z[V];dv=z[dn]/1000
        rows,cycles=metrics(t,v,z[CA]*1e6,dv)
        mean={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','rate_bpm','DDR100_mV_per_s') and all(r[k] is not None for r in rows)} if rows else {}
        if 'cycle_length_ms' in mean:mean['rate_bpm']=60000/mean['cycle_length_ms']
        for w in (50,100):
            vals=[]
            for r,(lo,hi) in zip(rows,cycles):
                p=int(np.argmin(abs(t-r['peak_time_ms'])));act=lo+int(np.argmax(dv[lo:p+1]));ix=np.flatnonzero((v[lo:p]<-40)&(v[lo+1:p+1]>=-40))
                if len(ix) and t[lo]+w<min(t[lo+int(ix[0])],t[act]):vals.append(float((np.interp(t[lo]+w,t,v)-v[lo])*1000/w))
            mean[f'DDR{w}_mV_per_s']=float(np.mean(vals)) if rows and len(vals)==len(rows) else None
        ix=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));times=t[ix]+(-40-v[ix])*(t[ix+1]-t[ix])/(v[ix+1]-v[ix]); intervals=np.diff(times)
        peaks=np.flatnonzero((v[1:-1]>v[:-2])&(v[1:-1]>=v[2:])&(v[1:-1]>0))+1
        span=float(np.ptp(v));
        return {'mean':mean,'duration_s':duration,'complete_cycles':len(rows),'positive_local_peaks':len(peaks),'ascending_crossings':len(ix),'crossing_times_ms':times.tolist(),'crossing_count_per_min':float(len(ix)*60/duration),'last_crossing_ms':float(times[-1]) if len(ix) else None,'crossing_interval_ms_range':[float(intervals.min()),float(intervals.max())] if len(intervals) else None,'classification':'complete_AP_metrics_available' if rows else ('quiescent_in_window' if not len(ix) and span<.01 else 'no_complete_AP_metrics'), 'ranges':{n:[float(z[n].min()),float(z[n].max())] for n in ION+SIG+CUR+EXTRA+[V,CAO]},'signal_means':{n:float(z[n].mean()) for n in SIG+EXTRA},'PLB_fraction_in_bounds':bool(z[PLB].min()>=0 and z[PLB].max()<=1)}
    def archive(label,z,stride=1):np.savez_compressed(a.out/(label+'.npz'),**{n:v[::stride] for n,v in z.items()})
    base_inputs=(1.8,0,0);s=sim();fine=sim(True);cmp=sim()
    z=record(s,12,base_inputs,.0001);base=summarize(z,12);expected=candidate['baseline']['mean']
    for k,lim in [('rate_bpm',.05),('APD90_ms',.2),('MDP_mV',.01),('Ca_amplitude_nM',.1)]:
        if abs(base['mean'][k]-expected[k])>lim:raise ValueError('Baseline regression: '+k)
    for inp in [(0.6,43.6,0),(3.,1000,0),(1.8,0,100)]:
        s.set_state(state);s.set_time(0);switch(s,inp);record(s,2,inp,.0001);switch(s,base_inputs);record(s,2,base_inputs,.0001)
    print('Baseline regression and input/recording preflight passed.',flush=True)
    if a.check_only:return
    report={'profile':'SAN-LINDER-TABLE6-CANDIDATE','source_sha256':SHA,'reconciliation_sha256':sha(a.reconciliation),'baseline_sha256':sha(a.baseline),'kPP1':23850,'paper':'https://doi.org/10.1113/JP287557','protocol':{'exposure_s':1000,'late_window_s':100,'fine_window_s':12,'agonist_withdrawal_s':100,'bath_recovery_s':300,'no_state_reset_within_branch':True,'coarse_step_s':.001,'fine_step_s':.0001,'note':'Abrupt bath/agonist steps, not published ramp; 2.4/3 mM and stress/ACh cases exploratory.'},'baseline':base,'branches':{}}
    traces={}
    for label,c,iso,ach in CASES:
        inp=(c,iso,ach);print(label,inp,flush=True);r={'Ca_o_mM':c,'ISO_nM':iso,'ACh_nM':ach,'status':'running'};report['branches'][label]=r
        try:
            s.set_state(state);s.set_time(0);switch(s,base_inputs);switch(s,inp)
            # Record entire exposure at 1 ms (10 s chunks) for sampled bounds and event continuity.
            lo=float('inf');hi=-float('inf');late=[]
            for i in range(100):
                z=record(s,10,inp,.001);lo=min(lo,float(z[PLB].min()));hi=max(hi,float(z[PLB].max()))
                if i>=90:late.append(z)
                if i==0:archive(label+'_onset',z)
            late={n:np.concatenate([b[n] for b in late]) for n in signals};r['late_100s']=summarize(late,100);r['exposure_sampled_PLB_range']=[lo,hi];archive(label+'_late100',late,2)
            # Detailed replay from the actual 1000-s state; no advance of main branch.
            fine.set_state(s.state());fine.set_time(s.time());switch(fine,inp);z=record(fine,12,inp,.0001);r['fine_endpoint_replay']=summarize(z,12);archive(label+'_fine',z,5);traces[label]=z
            if label in ('Ca_1.8','Ca_0.6','comp_0.6','stress_highCa','ACh_100'):
                cmp.set_state(s.state());cmp.set_time(s.time());switch(cmp,inp);g=record(cmp,2,inp,.0001)
                n=len(g[tn]);
                if not np.allclose(g[tn],z[tn][:n],rtol=0,atol=1e-9):raise ValueError('Comparison grid mismatch')
                r['solver_check']={'voltage_max_mV':float(np.max(abs(g[V]-z[V][:n]))),'calcium_max_nM':float(np.max(abs(g[CA]-z[CA][:n]))*1e6),'PLB_max_abs':float(np.max(abs(g[PLB]-z[PLB][:n])))}
            if iso or ach:
                wash=(c,0,0);switch(s,wash);z=record(s,100,wash,.001);r['agonist_withdrawal']=summarize(z,100);archive(label+'_withdrawal',z)
            switch(s,base_inputs);s.run(288,log=myokit.LOG_NONE);z=record(s,12,base_inputs,.0001);r['recovery']=summarize(z,12);r['status']='completed'
        except Exception as e:r['status']='failed';r['error']=type(e).__name__+': '+str(e);print(label,r['error'],flush=True)
        dump(a.out/'calcium_summary.json',report)
    fig,ax=plt.subplots(2,2,figsize=(10,7));rr=[r for k,r in report['branches'].items() if k.startswith('Ca_') and r['status']=='completed'];rr.sort(key=lambda r:r['Ca_o_mM']);x=[r['Ca_o_mM'] for r in rr]
    for aa,field,y in [(ax[0,0],'rate_bpm','Complete-cycle frequency (bpm)'),(ax[0,1],'APD90_ms','APD90 (ms)'),(ax[1,0],'Ca_amplitude_nM','Ca amplitude (nM)')]:
        aa.plot(x,[r['fine_endpoint_replay']['mean'].get(field,np.nan) for r in rr],'o-');aa.set_ylabel(y);aa.set_xlabel('Bath Ca (mM)');aa.grid(alpha=.2)
    ax[1,1].plot(x,[r['exposure_sampled_PLB_range'][1] for r in rr],'o-',label='Max sampled PLBp');ax[1,1].axhline(1,color='gray',ls=':');ax[1,1].set_xlabel('Bath Ca (mM)');ax[1,1].legend();ax[1,1].grid(alpha=.2)
    for label in ('comp_1.2','comp_0.6','stress_lowCa','stress_highCa'):
        r=report['branches'][label]
        if r['status']=='completed':ax[0,0].scatter(r['Ca_o_mM'],r['fine_endpoint_replay']['mean'].get('rate_bpm',np.nan),label=label);ax[1,1].scatter(r['Ca_o_mM'],r['exposure_sampled_PLB_range'][1],label=label)
    ax[0,0].legend(fontsize=7);ax[1,1].legend(fontsize=7);fig.tight_layout();fig.savefig(a.out/'calcium_dependence.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(2,1,figsize=(10,6),sharex=True)
    for label in ('Ca_1.8','Ca_1.2','Ca_0.6','comp_1.2','comp_0.6'):
        if label not in traces:continue
        z=traces[label];t=z[tn]-z[tn][0];ix=t<6;ax[0].plot(t[ix],z[V][ix],label=label);ax[1].plot(t[ix],z[CA][ix]*1e6,label=label)
    ax[0].set_ylabel('Vm (mV)');ax[1].set_ylabel('Ca (nM)');ax[1].set_xlabel('Time after exposure (s; phases not aligned)');ax[0].legend(fontsize=8)
    for aa in ax:aa.grid(alpha=.2)
    fig.tight_layout();fig.savefig(a.out/'calcium_traces.png',dpi=150);plt.close(fig);print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
