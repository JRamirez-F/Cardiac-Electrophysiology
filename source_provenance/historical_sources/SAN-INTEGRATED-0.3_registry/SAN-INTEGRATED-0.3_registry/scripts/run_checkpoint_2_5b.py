"""2.5b: dynamic-ion Loewe SAN, independent bath electrolyte perturbations.
Requires the exact CellML revision and 2.2b reconciliation used by 2.3.
No pacing, state resets within branches, ion clamps, or fitted parameters.
"""
import argparse, hashlib, json, traceback, csv
from pathlib import Path
import numpy as np
import myokit, myokit.formats
from run_checkpoint_2_2 import regularize_ach_gate, metrics, dump, plt
from run_checkpoint_2_2b import SHA, replace_fl, replace_sk, IONS, RYR, V, CA, CURRENTS
BASE={'Ionic_values.Ko':5.4,'Ionic_values.Cao':1.8,'Ionic_values.Nao':140.}
GRID={'K':('Ionic_values.Ko',[3.,3.5,4.5,5.4,6.,7.,8.,9.]),'Ca':('Ionic_values.Cao',[.6,.8,1.,1.2,1.4,1.6,1.8,2.4,3.]),'Na':('Ionic_values.Nao',[120.,130.,135.,140.,145.,150.])}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('cellml',type=Path);ap.add_argument('--reconciliation',type=Path,default=Path('checkpoint_2_2b_results/reconciliation_summary.json'));ap.add_argument('--out',type=Path,default=Path('checkpoint_2_5b_results'));ap.add_argument('--check-only',action='store_true');a=ap.parse_args()
    rec=json.loads(a.reconciliation.read_text(encoding='utf-8'))
    if sha(a.cellml)!=SHA or rec['source_sha256']!=SHA:raise ValueError('Use exact CellML revision from 2.2b/2.3: '+SHA)
    m=myokit.formats.importer('cellml').model(str(a.cellml));patch=regularize_ach_gate(m);changes=[replace_fl(m),replace_sk(m)];m.validate()
    ref=rec['branches']['table_both'];saved=ref['state_after_conditioning'];names=[v.qname() for v in m.states()]
    if len(names)!=35 or set(names)!=set(saved) or [x['new'] for x in changes]!=[x['new'] for x in ref['diagnostic_changes']]:raise ValueError('Candidate mismatch')
    if m.binding('pace') is not None or m.time().unit()!=myokit.parse_unit('s'):raise ValueError('Unexpected time or pacing')
    for n,x in BASE.items():
        if not m.get(n).is_literal() or abs(m.get(n).eval()-x)>1e-10:raise ValueError('Bath mismatch: '+n)
    for n in ['Rate_modulation_experiments.ACh','Rate_modulation_experiments.Iso_1_uM']:
        if m.get(n).eval()!=0:raise ValueError('Unexpected autonomic input')
    init=[saved[n] for n in names];m.set_initial_values(init);tn=m.time().qname();dn='dot('+V+')'
    signals=list(dict.fromkeys([tn,dn]+names+CURRENTS+['Ca_SR_release.j_SRCarel','Ca_intracellular_fluxes.j_up']))
    # All channels/fluxes selected here must be dynamic; do not log literals.
    for n in signals:
        if n!=dn and m.get(n).is_constant():raise ValueError('Unexpected constant signal: '+n)
    def sim(fine=False):
        s=myokit.Simulation(m,None);s.set_tolerance(abs_tol=1e-11 if fine else 1e-9,rel_tol=1e-10 if fine else 1e-8);s.set_max_step_size(.0001 if fine else .001);return s
    def switch(s,bath):
        before=np.asarray(s.state());t=s.time()
        for n,x in bath.items():s.set_constant(n,x)
        if not np.array_equal(before,s.state()) or s.time()!=t:raise ValueError('State/time discontinuity')
    def record(s,duration,dt):
        d=s.run(duration,log=signals,log_interval=dt).npview();z={n:np.asarray(d[n],float) for n in signals}
        if not all(np.isfinite(v).all() for v in z.values()):raise ValueError('Nonfinite sample')
        if any(z[n].min()<=0 for n in IONS):raise ValueError('Nonpositive ion concentration')
        return z
    def summarize(z,duration):
        t=(z[tn]-z[tn][0])*1000;v=z[V];dv=z[dn]/1000;rows,cycles=metrics(t,v,z[CA]*1e6,dv)
        mm={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','rate_bpm','DDR100_mV_per_s') and all(r[k] is not None for r in rows)} if rows else {}
        if 'cycle_length_ms' in mm:mm['rate_bpm']=60000/mm['cycle_length_ms']
        ix=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));fr=(-40-v[ix])/(v[ix+1]-v[ix]);cross=t[ix]+fr*(t[ix+1]-t[ix]);ints=np.diff(cross)
        for w in (50,100):
            vals=[]
            for r,(lo,hi) in zip(rows,cycles):
                p=int(np.argmin(abs(t-r['peak_time_ms'])));act=lo+int(np.argmax(dv[lo:p+1]));i=np.flatnonzero((v[lo:p]<-40)&(v[lo+1:p+1]>=-40))
                if len(i) and t[lo]+w<min(t[lo+int(i[0])],t[act]):vals.append(float((np.interp(t[lo]+w,t,v)-v[lo])*1000/w))
            mm[f'DDR{w}_mV_per_s']=float(np.mean(vals)) if rows and len(vals)==len(rows) else None
        phase={n:z[n][ix]+fr*(z[n][ix+1]-z[n][ix]) for n in IONS}
        drift={n:float((q[-1]-q[0])/(cross[-1]-cross[0])*1e6) for n,q in phase.items()} if len(cross)>1 else None # mM/ms -> uM/s
        ry=sum(z[n] for n in RYR);peaks=np.flatnonzero((v[1:-1]>v[:-2])&(v[1:-1]>=v[2:])&(v[1:-1]>0))+1
        return {'mean':mm,'duration_s':duration,'complete_cycles':len(rows),'positive_local_peaks':len(peaks),'ascending_crossings':len(ix),'crossing_times_ms':cross.tolist(),'crossing_interval_ms_range':[float(ints.min()),float(ints.max())] if len(ints) else None,'classification':'complete_AP_metrics_available' if rows else ('quiescent_in_window' if not len(ix) and np.ptp(v)<.01 else 'no_complete_AP_metrics'),'voltage_range_mV':[float(v.min()),float(v.max())],'ion_ranges_mM':{n:[float(z[n].min()),float(z[n].max())] for n in IONS},'phase_matched_ion_drift_uM_per_s':drift,'ryr_sum_range':[float(ry.min()),float(ry.max())],'current_ranges_nA':{n:[float(z[n].min()),float(z[n].max())] for n in CURRENTS}}
    s=sim();fine=sim(True);cmp=sim();b=summarize(record(s,12,.0001),12)
    for k,lim in [('cycle_length_ms',.2),('APD90_ms',.2),('MDP_mV',.02),('Ca_amplitude_nM',.1)]:
        if abs(b['mean'][k]-ref['refined']['mean'][k])>lim:raise ValueError('Baseline replay mismatch: '+k)
    for ion,(n,values) in GRID.items():
        s.set_state(init);s.set_time(0);switch(s,BASE);switch(s,{n:values[0]});record(s,2,.0001);switch(s,BASE);record(s,2,.0001)
    print('Baseline and input preflight passed:',b['mean'],flush=True)
    if a.check_only:return
    root=a.out;i=2
    while a.out.exists():a.out=root.with_name(root.name+'_'+str(i));i+=1
    a.out.mkdir(parents=True);(a.out/'candidate.mmt').write_text(m.code(),encoding='utf-8');dump(a.out/'initial_state.json',saved)
    report={'profile':'SAN-LOEWE-TABLE-0.1','source_sha256':SHA,'reconciliation_sha256':sha(a.reconciliation),'table_changes':changes,'regularization':patch,'paper':'https://doi.org/10.1016/j.bpj.2019.07.037','baseline':b,'bath_control_mM':BASE,'protocol':{'exposure_s':1000,'recovery_s':1000,'late_window_s':100,'fine_replay_s':12,'no_state_reset_within_branch':True,'standard_solver':{'atol':1e-9,'rtol':1e-8,'max_step_s':.001},'refined_solver':{'atol':1e-11,'rtol':1e-10,'max_step_s':.0001},'note':'Independent abrupt single-ion bath changes; no electroneutrality/osmolarity adjustment or autonomic compensation. Not clinical thresholds.'},'branches':{}}
    def archive(label,z,stride=1):np.savez_compressed(a.out/(label+'.npz'),**{n:v[::stride] for n,v in z.items()})
    def snap(s):return dict(zip(names,map(float,s.state())))
    def exposure(s,label):
        z=record(s,12,.0001);archive(label+'_acute',z,5);acute=summarize(z,12);history={'12':snap(s)}
        for end in (100,300,600,900):
            target=start+end;s.run(target-s.time(),log=myokit.LOG_NONE);history[str(end)]=snap(s)
        z=record(s,100,.001);history['1000']=snap(s);late=summarize(z,100);archive(label+'_late',z,2)
        return {'acute':acute,'late_100s':late,'state_history':history}
    cases=[('control','control',None,None)]+[(f'{ion}_{x:g}',ion,n,x) for ion,(n,values) in GRID.items() for x in values if x!=BASE[n]];traces={}
    for label,ion,n,x in cases:
        r={'ion':ion,'concentration_mM':x,'status':'running'};report['branches'][label]=r;print(label,flush=True)
        try:
            bath=dict(BASE)
            if n:bath[n]=x
            s.set_state(init);s.set_time(0);switch(s,BASE);switch(s,bath);start=s.time();r['exposure']=exposure(s,label)
            fine.set_state(s.state());fine.set_time(s.time());switch(fine,bath);z=record(fine,12,.0001);r['fine_endpoint_replay']=summarize(z,12);archive(label+'_fine',z,5);traces[label]={k:z[k][::5].copy() for k in (tn,V,CA)}
            if label in ('control','K_3','K_9','Ca_0.6','Ca_3','Na_120','Na_150'):
                cmp.set_state(s.state());cmp.set_time(s.time());switch(cmp,bath);g=record(cmp,2,.0001);nn=len(g[tn]);
                if not np.allclose(g[tn],z[tn][:nn],atol=1e-9,rtol=0):raise ValueError('Replay grid mismatch')
                r['solver_check']={'voltage_max_mV':float(np.max(abs(g[V]-z[V][:nn]))),'calcium_max_nM':float(np.max(abs(g[CA]-z[CA][:nn]))*1e6)}
            switch(s,BASE);start=s.time();r['recovery']=exposure(s,label+'_recovery');r['status']='completed'
        except Exception as e:r.update(status='failed_or_invalid',error=str(e),traceback=traceback.format_exc());print(label,str(e),flush=True)
        dump(a.out/'electrolyte_summary.json',report)
    def result(label,phase='exposure'):
        return report['branches'][label].get(phase,{}).get('late_100s',{})
    def val(q,k):
        if k=='rate_bpm' and q.get('classification')=='quiescent_in_window':return 0.
        v=q.get('mean',{}).get(k);return np.nan if v is None else v
    with (a.out/'electrolyte_summary.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['case','status','phase','classification','rate_bpm','APD90_ms','Ca_amplitude_nM','Nai_min_mM','Nai_max_mM','Ki_min_mM','Ki_max_mM']);
        for label,r in report['branches'].items():
            for phase in ('exposure','recovery'):
                q=result(label,phase);w.writerow([label,r['status'],phase,q.get('classification')]+[val(q,k) for k in ('rate_bpm','APD90_ms','Ca_amplitude_nM')]+[v for n in IONS[:2] for v in q.get('ion_ranges_mM',{}).get(n,[None,None])])
    fig,axs=plt.subplots(5,3,figsize=(15,15),sharex='col');fig2,ax2=plt.subplots(2,3,figsize=(15,7),sharex='col')
    for col,(ion,(n,values)) in enumerate(GRID.items()):
        labels=['control' if x==BASE[n] else f'{ion}_{x:g}' for x in values]
        for row,(key,yl) in enumerate([('rate_bpm','Frequency (bpm)'),('APD90_ms','APD90 (ms)'),('Ca_amplitude_nM','Ca amplitude (nM)'),(IONS[0],'Intracellular Na (mM)'),(IONS[1],'Intracellular K (mM)')]):
            ax=axs[row,col]
            for phase in ('exposure','recovery'):
                yy=[]
                for label in labels:
                    q=result(label,phase);rng=q.get('ion_ranges_mM',{}).get(key);yy.append(float(np.mean(rng)) if rng else val(q,key))
                ax.plot(values,yy,'o-',label=phase)
            ax.set_ylabel(yl);ax.grid(alpha=.2);ax.legend(fontsize=7)
        for label,x in zip(labels,values):
            if label not in traces:continue
            z=traces[label];t=z[tn]-z[tn][0];mask=t<=6
            ax2[0,col].plot(t[mask],z[V][mask],label=f'{x:g}',lw=.8);ax2[1,col].plot(t[mask],z[CA][mask]*1e6,label=f'{x:g}',lw=.8)
        axs[0,col].set_title(ion);axs[-1,col].set_xlabel('Bath '+ion+' (mM)');ax2[0,col].set_title(ion);ax2[1,col].set_xlabel('Endpoint replay (s; phases not aligned)')
        for row,yl in enumerate(('Vm (mV)','Cytosolic Ca (nM)')):ax2[row,col].set_ylabel(yl);ax2[row,col].grid(alpha=.2);ax2[row,col].legend(fontsize=7)
    fig.tight_layout();fig.savefig(a.out/'electrolyte_dependence.png',dpi=150);plt.close(fig);fig2.tight_layout();fig2.savefig(a.out/'electrolyte_traces.png',dpi=150);plt.close(fig2)
    print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
