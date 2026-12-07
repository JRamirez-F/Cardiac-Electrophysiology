"""Checkpoint 2.2b: diagnostic reconciliation of author CellML and EMBC 2019 Table I.
Keep run_checkpoint_2_2.py in the same directory. No source files are modified.
Run: python run_checkpoint_2_2b.py LoeweLutzFabbriSeveri_2021_revision.cellml --baseline checkpoint_2_2_results/san_summary.json
"""
import argparse, hashlib, json, csv
from pathlib import Path
import numpy as np
import myokit
import myokit.formats
from run_checkpoint_2_2 import regularize_ach_gate, metrics, dump, plt

SHA='7e372f1b04e53f0ec0bb34a1e6087c40907ff47009e2d8e436452bc583f11781'
TABLE='https://www.waves.kit.edu/downloads/CRC1173_Preprint_2019-16.pdf'
V='Membrane.V_ode'; CA='Ca_dynamics.Cai'; FL='i_CaL_fL_gate.fL_infinity'; KFL='i_CaL_fL_gate.k_fL'; SK='i_SK_x_gate.EC50_SK'
RYR=['Ca_SR_release.'+x for x in ('R','O','I','RI')]
IONS=['Nai_concentration.Nai','Ki_concentration.Ki',CA,'Ca_dynamics.Ca_sub','Ca_dynamics.Ca_nsr','Ca_dynamics.Ca_jsr']
CURRENTS=['i_f.i_f','i_CaL.i_CaL','i_CaT.i_CaT','i_Kr.i_Kr','i_SK.i_SK','i_NaCa.i_NaCa','i_NaK.i_NaK']
TARGET={'cycle_length_ms':828.,'MDP_mV':-60.9,'peak_mV':26.8,'max_dVdt_V_per_s':6.5,'APD20_ms':73.8,'APD50_ms':108.2,'APD90_ms':130.4,'DDR100_mV_per_s':75.7,'Ca_min_nM':111.,'Ca_max_nM':263.,'Ca_amplitude_nM':152.}

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mean(rows):
    return {k:float(np.mean([r[k] for r in rows])) for k in TARGET if rows and all(r[k] is not None for r in rows)}
def replace_fl(m):
    var=m.get(FL); old=var.rhs(); k=m.get(KFL)
    if abs(k.eval()-5.1737)>1e-10:raise ValueError('Unexpected k_fL')
    # Replace exactly one AST subexpression: 5.3 mV + k_fL -> k_fL.
    candidates=[x for x in old.walk() if isinstance(x,myokit.Plus) and isinstance(x[0],myokit.Number) and abs(x[0].eval()-5.3)<1e-12 and x[1]==myokit.Name(k)]
    if len(candidates)!=1:raise ValueError('Unexpected fL denominator: '+old.code())
    new=old.clone(subst={candidates[0]:myokit.Name(k)})
    var.set_rhs(new)
    return {'variable':FL,'old':old.code(),'new':new.code(),'reason':'Diagnostic use of the absolute k_fL slope listed in Table I, rather than adding original 5.3 mV.'}
def replace_sk(m):
    var=m.get(SK);old=var.rhs()
    if abs(var.eval()-.7)>1e-12:raise ValueError('Unexpected EC50_SK')
    var.set_rhs(myokit.Number(.0007,var.unit()))
    return {'variable':SK,'old':old.code(),'new':var.rhs().code(),'reason':'Diagnostic use of Table I EC50_SK = 0.0007 mM.'}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cellml',type=Path);p.add_argument('--baseline',type=Path,default=Path('checkpoint_2_2_results/san_summary.json'));p.add_argument('--out',type=Path,default=Path('checkpoint_2_2b_results'));p.add_argument('--seconds',type=float,default=100.);a=p.parse_args()
    if a.seconds<100:raise ValueError('Use at least 100 s for re-equilibration.')
    if a.out.exists():raise FileExistsError(a.out)
    base=json.loads(a.baseline.read_text(encoding='utf-8'))
    if digest(a.cellml)!=SHA or base['source_sha256']!=SHA:raise ValueError('Source hash does not match Checkpoint 2.2.')
    original=myokit.formats.importer('cellml').model(str(a.cellml));patch=regularize_ach_gate(original)
    names=[v.qname() for v in original.states()]; saved=base['checkpoints']['300']['state_at_conditioning_boundary']
    if set(names)!=set(saved) or len(names)!=35:raise ValueError('Unexpected state mapping.')
    if original.time().unit()!=myokit.parse_unit('s') or original.get(V).unit()!=myokit.parse_unit('mV'):raise ValueError('Unexpected units.')
    if original.binding('pace') is not None:raise ValueError('Unexpected pacing binding.')
    for key in ['Rate_modulation_experiments.ACh','Rate_modulation_experiments.Iso_1_uM']:
        if original.get(key).eval()!=0:raise ValueError('Unexpected autonomic input.')
    a.out.mkdir(parents=True);results={};traces={};tname=original.time().qname();dn='dot('+V+')'
    signals=list(dict.fromkeys([tname,V,CA,dn]+names+CURRENTS))
    for label,do_fl,do_sk in [('repository',False,False),('table_fL_only',True,False),('table_SK_only',False,True),('table_both',True,True)]:
        print('Running',label,flush=True);m=original.clone();changes=[]
        if do_fl:changes.append(replace_fl(m))
        if do_sk:changes.append(replace_sk(m))
        m.validate();(a.out/(label+'.mmt')).write_text(m.code(),encoding='utf-8')
        # Identical independently branched initial state; no resetting within a branch.
        sim=myokit.Simulation(m,None);sim.set_state([saved[n] for n in names]);sim.set_tolerance(abs_tol=1e-9,rel_tol=1e-8);sim.set_max_step_size(.001)
        sim.run(a.seconds,log=myokit.LOG_NONE);end=sim.state();end_t=sim.time()
        def observe(s,dt):
            raw=s.run(12,log=signals,log_interval=dt).npview();z={k:np.asarray(raw[k],dtype=float) for k in signals}
            if not all(np.isfinite(x).all() for x in z.values()):raise ValueError(label+': nonfinite sample')
            if any(np.min(z[n])<=0 for n in IONS):raise ValueError(label+': nonpositive concentration')
            t=(z[tname]-z[tname][0])*1000;v=z[V];rows,_=metrics(t,v,z[CA]*1e6,z[dn]/1000)
            inds=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));phases=[]
            for i in inds:
                f=(-40-v[i])/(v[i+1]-v[i]);phases.append({n:float(z[n][i]+f*(z[n][i+1]-z[n][i])) for n in names})
            delta={n:phases[-1][n]-phases[-2][n] for n in names} if len(phases)>=2 else None
            ry=sum(z[n] for n in RYR)
            report={'cycles':rows,'mean':mean(rows),'phase_crossings':len(inds),'phase_delta_last_two':delta,'ion_ranges_mM':{n:[float(z[n].min()),float(z[n].max())] for n in IONS},'ryr_sum_range':[float(ry.min()),float(ry.max())],'ryr_initial_sum':sum(saved[n] for n in RYR),'peak_SK_nA':float(np.max(z['i_SK.i_SK'])),'min_SK_nA':float(np.min(z['i_SK.i_SK']))}
            return z,report
        z,standard=observe(sim,.0001)
        fine=myokit.Simulation(m,None);fine.set_state(end);fine.set_time(end_t);fine.set_tolerance(abs_tol=1e-11,rel_tol=1e-10);fine.set_max_step_size(.0001)
        zz,refined=observe(fine,.00005)
        if len(z[tname])*2!=len(zz[tname]) or not np.allclose(z[tname],zz[tname][::2],rtol=0,atol=1e-9):raise ValueError('Grid mismatch')
        diffs={'voltage_max_mV':float(np.max(abs(z[V]-zz[V][::2]))),'calcium_max_nM':float(np.max(abs(z[CA]-zz[CA][::2]))*1e6)}
        results[label]={'diagnostic_changes':changes,'standard':standard,'refined':refined,'common_grid_discrepancies':diffs,'difference_from_table':{k:val-TARGET[k] for k,val in refined['mean'].items()},'state_after_conditioning':dict(zip(names,map(float,end)))}
        np.savez_compressed(a.out/(label+'.npz'),**zz);traces[label]=zz
        print(label,refined['mean'],flush=True)
        dump(a.out/'reconciliation_summary.json',{'status':'DIAGNOSTIC_ONLY_NOT_PRODUCTION','source_sha256':SHA,'baseline_sha256':digest(a.baseline),'table_source':TABLE,'table_target_rounded':TARGET,'regularization':patch,'conditioning_seconds':a.seconds,'standard_solver':{'atol':1e-9,'rtol':1e-8,'max_step_s':.001,'sample_s':.0001},'refined_solver':{'atol':1e-11,'rtol':1e-10,'max_step_s':.0001,'sample_s':.00005},'branches':results})
    with (a.out/'comparison.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['branch']+list(TARGET));w.writerow(['published_rounded']+list(TARGET.values()));
        for label,r in results.items():w.writerow([label]+[r['refined']['mean'].get(k,'') for k in TARGET])
    fig,axes=plt.subplots(3,1,figsize=(12,9),sharex=True)
    for label,z in traces.items():
        t=(z[tname]-z[tname][0])*1000;mask=t<=3000
        for ax,key,scale in zip(axes,[V,CA,'i_SK.i_SK'],[1,1e6,1]):ax.plot(t[mask],z[key][mask]*scale,label=label,lw=1)
    for ax,yl in zip(axes,['Vm (mV)','Cytosolic Ca (nM)','ISK (nA)']):ax.set_ylabel(yl);ax.grid(alpha=.2);ax.legend(fontsize=8)
    axes[-1].set_xlabel('Time after conditioning (ms); phases not aligned');fig.tight_layout();fig.savefig(a.out/'reconciliation.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve())
if __name__=='__main__':main()
