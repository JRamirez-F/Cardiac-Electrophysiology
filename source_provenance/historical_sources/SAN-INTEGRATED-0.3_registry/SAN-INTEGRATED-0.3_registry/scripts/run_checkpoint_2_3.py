"""Checkpoint 2.3: graded current inhibition in the table-reconciled Loewe SAN.
Requires run_checkpoint_2_2.py, run_checkpoint_2_2b.py and the original 2021
CellML revision. No state reset between exposure and recovery. No pacing.
All interventions are idealized scaling, not drug-specific models.
"""
import argparse, csv, hashlib, json, traceback
from pathlib import Path
import numpy as np
import myokit
import myokit.formats
from run_checkpoint_2_2 import regularize_ach_gate, metrics, dump, plt
from run_checkpoint_2_2b import SHA, replace_fl, replace_sk, IONS, RYR, V, CA, mean

PROFILE='SAN-LOEWE-TABLE-0.1'
BLOCKS={'If':['i_f.g_f_Na','i_f.g_f_K'], 'ICaT':['i_CaT.P_CaT'],
        'ICaL':['i_CaL.P_CaL'], 'NCX':['i_NaCa.K_NaCa'], 'ISK':['i_SK.g_SK']}
CUR={'If':'i_f.i_f','ICaT':'i_CaT.i_CaT','ICaL':'i_CaL.i_CaL','NCX':'i_NaCa.i_NaCa','ISK':'i_SK.i_SK'}

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cellml',type=Path)
    p.add_argument('--reconciliation',type=Path,default=Path('checkpoint_2_2b_results/reconciliation_summary.json'))
    p.add_argument('--out',type=Path,default=Path('checkpoint_2_3_results'))
    p.add_argument('--seconds',type=float,default=100.)
    a=p.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    if a.seconds<20:raise ValueError('Exposure and recovery must each be at least 20 s.')
    rec=json.loads(a.reconciliation.read_text(encoding='utf-8'))
    if sha(a.cellml)!=SHA or rec['source_sha256']!=SHA:raise ValueError('Unrecognized CellML revision')
    model=myokit.formats.importer('cellml').model(str(a.cellml));patch=regularize_ach_gate(model)
    changes=[replace_fl(model),replace_sk(model)];model.validate()
    if model.binding('pace') is not None or model.time().unit()!=myokit.parse_unit('s'):raise ValueError('Unexpected pacing or time units')
    for key in ['Rate_modulation_experiments.ACh','Rate_modulation_experiments.Iso_1_uM']:
        if model.get(key).eval()!=0:raise ValueError('Unexpected autonomic input')
    names=[v.qname() for v in model.states()];saved=rec['branches']['table_both']['state_after_conditioning']
    if len(names)!=35 or set(names)!=set(saved):raise ValueError('State mapping mismatch')
    if [x['new'] for x in changes]!=[x['new'] for x in rec['branches']['table_both']['diagnostic_changes']]:raise ValueError('Reconciliation mismatch')
    initial=[saved[n] for n in names];tname=model.time().qname();dn='dot('+V+')'
    params={n:float(model.get(n).eval()) for group in BLOCKS.values() for n in group}
    if not all(model.get(n).is_literal() for n in params):raise ValueError('Nonliteral block parameter')
    signals=list(dict.fromkeys([tname,dn]+names+list(CUR.values())+['i_Kr.i_Kr','i_NaK.i_NaK','i_f.i_fNa','i_f.i_fK','i_CaL.i_siCa','i_CaL.i_siNa','i_CaL.i_siK','Ca_SR_release.j_SRCarel','Ca_intracellular_fluxes.j_up']))
    a.out.mkdir(parents=True);(a.out/'candidate.mmt').write_text(model.code(),encoding='utf-8')
    dump(a.out/'initial_state.json',saved)
    report={'profile':PROFILE,'status':'DEVELOPMENT_CANDIDATE_NOT_PRODUCTION','source_sha256':SHA,'reconciliation_sha256':sha(a.reconciliation),'regularization':patch,'table_changes':changes,'block_parameters_native_units':params,'adapted_window_start_s':a.seconds,'recovery_late_window_start_s':a.seconds,'observation_s':12,'saved_trace_sample_s':.001,'solver':{'atol':1e-9,'rtol':1e-8,'max_step_s':.001,'sample_s':.0001},'published_full_If_block_CL_increase_percent':25.9,'branches':{}}
    def sim():
        s=myokit.Simulation(model,None);s.set_state(initial);s.set_tolerance(abs_tol=1e-9,rel_tol=1e-8);s.set_max_step_size(.001);return s
    def record(s,seconds,dt=.0001):
        raw=s.run(seconds,log=signals,log_interval=dt).npview();z={k:np.asarray(raw[k],dtype=float) for k in signals}
        if not all(np.isfinite(x).all() for x in z.values()):raise ValueError('Nonfinite sample')
        if any(z[n].min()<=0 for n in IONS):raise ValueError('Nonpositive ion concentration')
        t=(z[tname]-z[tname][0])*1000;v=z[V];rows,_=metrics(t,v,z[CA]*1e6,z[dn]/1000)
        # Detection deliberately separate from complete-cycle metrics: a
        # missing positive peak does not prove electrical silence/arrest.
        pp=np.flatnonzero((v[1:-1]>v[:-2])&(v[1:-1]>=v[2:])&(v[1:-1]>0))+1
        crossings=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));phase=[]
        for i in crossings:
            f=(-40-v[i])/(v[i+1]-v[i]);phase.append({n:float(z[n][i]+f*(z[n][i+1]-z[n][i])) for n in names})
        ry=sum(z[n] for n in RYR)
        r={'cycles':rows,'mean':mean(rows),'complete_cycle_count':len(rows),'positive_local_peaks':len(pp),'ascending_minus40_crossings':len(crossings),'phase_delta_last_two':{n:phase[-1][n]-phase[-2][n] for n in names} if len(phase)>1 else None,'voltage_range_mV':[float(v.min()),float(v.max())],'ion_ranges_mM':{n:[float(z[n].min()),float(z[n].max())] for n in IONS},'ryr_sum_range':[float(ry.min()),float(ry.max())],'currents_nA':{k:{'min':float(z[n].min()),'max':float(z[n].max())} for k,n in CUR.items()}}
        r['rate_bpm_from_complete_cycles']=60000/r['mean']['cycle_length_ms'] if 'cycle_length_ms' in r['mean'] else None
        return z,r
    def save_trace(path,z):
        # Metrics use full 0.1 ms samples; archive 1 ms display traces to limit disk use.
        np.savez_compressed(path,**{k:v[::10] for k,v in z.items()})
    def setblock(s,target,fraction):
        before=np.array(s.state());
        for n in BLOCKS.get(target,[]):s.set_constant(n,params[n]*(1-fraction))
        jump=float(np.max(np.abs(np.array(s.state())-before)))
        if jump!=0:raise ValueError('Instantaneous state change')
        return jump
    # Independent baseline regression from frozen candidate state.
    b=sim();z,base=record(b,12);expected=rec['branches']['table_both']['refined']['mean']
    errors={k:base['mean'][k]-expected[k] for k in expected}
    if abs(errors['cycle_length_ms'])>.2 or abs(errors['APD90_ms'])>.2 or abs(errors['peak_mV'])>.02 or abs(errors['Ca_amplitude_nM'])>.1:raise ValueError('Baseline replay failed: '+str(errors))
    report['baseline_replay']={'metrics':base,'difference_from_refined':errors};save_trace(a.out/'baseline.npz',z)
    dump(a.out/'block_summary.json',report)
    cases=[('control',0)]+[(k,f) for k in ('If','ICaT','ICaL','NCX') for f in (.25,.5,.75,1.)]+[('ISK',1.)]
    traces={}
    for target,f in cases:
        label=f'{target}_{round(f*100):03d}';print('Running',label,flush=True)
        s=None;stage='initialization';r={'target':target,'fraction_block':f,'phases':{}}
        try:
            s=sim();stage='apply';r['onset_state_jump']=setblock(s,target,f)
            # First 12 s; then continue to the selected exposure boundary.
            stage='acute';z,r['phases']['acute']=record(s,12);save_trace(a.out/(label+'_acute.npz'),z)
            stage='conditioning';s.run(a.seconds-12,log=myokit.LOG_NONE)
            stage='adapted';z,r['phases']['adapted']=record(s,12);save_trace(a.out/(label+'_adapted.npz'),z);traces[label]={k:z[k][::10].copy() for k in (tname,V,CA)}
            r['actual_exposure_s']=a.seconds+12
            stage='restore';r['restore_state_jump']=setblock(s,target,0)
            stage='recovery_acute';z,r['phases']['recovery_acute']=record(s,12);save_trace(a.out/(label+'_recovery_acute.npz'),z)
            stage='recovery_conditioning';s.run(a.seconds-12,log=myokit.LOG_NONE)
            stage='recovery_late';z,r['phases']['recovery_late']=record(s,12);save_trace(a.out/(label+'_recovery_late.npz'),z)
            r['status']='completed';r['final_state']=dict(zip(names,map(float,s.state())))
        except Exception as e:
            r.update(status='failed_or_invalid',failed_stage=stage,error=str(e),traceback=traceback.format_exc());print(label,stage,str(e),flush=True)
        report['branches'][label]=r;dump(a.out/'block_summary.json',report)
    control=report['branches']['control_000']['phases'].get('adapted',{}).get('mean',{}).get('cycle_length_ms')
    full=report['branches']['If_100']['phases'].get('adapted',{}).get('mean',{}).get('cycle_length_ms')
    report['If_full_block_benchmark']={'reference_CL_change_percent':25.9,'observed_CL_change_percent':100*(full/control-1) if control and full else None,'note':'Comparison to published functional benchmark; no fitted correction.'}
    dump(a.out/'block_summary.json',report)
    with (a.out/'block_comparison.csv').open('w',newline='',encoding='utf-8') as fp:
        w=csv.writer(fp);w.writerow(['target','block_pct','status','phase','rate_bpm','CL_ms','APD90_ms','MDP_mV','Ca_amplitude_nM','complete_cycles','positive_peaks','V_min_mV','V_max_mV'])
        for r in report['branches'].values():
            for phase,q in r['phases'].items():
                m=q['mean'];w.writerow([r['target'],100*r['fraction_block'],r['status'],phase,q['rate_bpm_from_complete_cycles'],m.get('cycle_length_ms'),m.get('APD90_ms'),m.get('MDP_mV'),m.get('Ca_amplitude_nM'),q['complete_cycle_count'],q['positive_local_peaks'],*q['voltage_range_mV']])
    fig,axs=plt.subplots(4,2,figsize=(13,12),sharex='col')
    for i,k in enumerate(('If','ICaT','ICaL','NCX')):
        for label in ['control_000']+[f'{k}_{x:03d}' for x in (25,50,75,100)]:
            if label not in traces:continue
            z=traces[label];t=(z[tname]-z[tname][0])*1000;mask=t<6000
            axs[i,0].plot(t[mask],z[V][mask],label=label,lw=.8);axs[i,1].plot(t[mask],z[CA][mask]*1e6,label=label,lw=.8)
        axs[i,0].set_ylabel(k+' | Vm (mV)');axs[i,1].set_ylabel('Ca (nM)')
        for ax in axs[i]:ax.grid(alpha=.2);ax.legend(fontsize=7)
    for ax in axs[-1]:ax.set_xlabel('Adapted time (ms; phases not aligned)')
    fig.tight_layout();fig.savefig(a.out/'block_traces.png',dpi=150);plt.close(fig)
    fig,axs=plt.subplots(2,2,figsize=(11,8),sharex=True)
    for ax,key,yl in zip(axs.flat,['cycle_length_ms','APD90_ms','DDR100_mV_per_s','Ca_amplitude_nM'],['Cycle length (ms)','APD90 (ms)','DDR100 (mV/s)','Ca amplitude (nM)']):
        for k in ('If','ICaT','ICaL','NCX'):
            yy=[]
            for x in (0,25,50,75,100):
                label='control_000' if x==0 else f'{k}_{x:03d}';yy.append(report['branches'][label]['phases'].get('adapted',{}).get('mean',{}).get(key,np.nan))
            ax.plot([0,25,50,75,100],yy,'o-',label=k)
        ax.set_ylabel(yl);ax.grid(alpha=.2);ax.legend(fontsize=8)
    for ax in axs[-1]:ax.set_xlabel('Idealized inhibition (%)')
    fig.tight_layout();fig.savefig(a.out/'block_dependence.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
