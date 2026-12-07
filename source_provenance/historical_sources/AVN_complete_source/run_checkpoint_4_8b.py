"""CP4.8b: native extracellular K sensitivity in the frozen five-cell AVN.
Requires the same local dependencies and validated CP4.5 archive as CP4.7a-v2.
No native model files or RHS equations are modified. Bath K is stepped uniformly.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import zipfile
import numpy as np
import run_checkpoint_4_7a_v2 as base

p4, p5, h = base.p4, base.p5, base.h
MODEL = '418f303145a3d53d52748ffd61779935b22eaeb33b23931e6d0740b32f724e52'
BASE_SCRIPT = 'c72d0425811417448db40c3feff78303953e1448eb8e8b1b63f85a96907b5040'
CELLS = ['AN', 'N1', 'N2', 'N3', 'NH']
RATES = [825, 325, 225]
DOSES = [3., 4., 5.4, 7., 9.]
NATIVE = 5.4
CURRENTS = ['rapid_delayed_rectifier_potassium_current.i_Kr',
            'transient_outward_potassium_current.i_to',
            'time_independent_potassium_current.i_K1',
            'sodium_potassium_pump.i_p',
            'L_type_calcium_current.i_CaL', 'fast_sodium_current.i_Na',
            'sodium_calcium_exchange_current.i_NaCa',
            'acetylcholine_sensitive_current.i_ACh']
GATES = ['fast_sodium_current_h1_gate.h1', 'fast_sodium_current_h2_gate.h2',
         'L_type_calcium_current_d_gate.d', 'L_type_calcium_current_f_gate.f',
         'L_type_calcium_current_f2_gate.f2']
CALCIUM = ['intracellular_calcium_concentration.' + x for x in ('Cai','Casub','Ca_rel','Ca_up')]
EXTRA = CURRENTS + GATES + CALCIUM

def sha(b): return hashlib.sha256(b).hexdigest()
def q(cell, suffix): return cell + '_' + suffix
def kname(cell): return q(cell, 'extracellular_potassium_concentration.Kc')
def label(phase): return 'exposure' if phase == 'ACh' else phase

def clean_delays(windows, cells):
    return [w['AN_NH_delay_ms'] for w in windows if w['forward_0mV'] and w['forward_upstroke']
            and all(w['counts'][k] == 1 for k in cells) and w['AN_NH_delay_ms'] is not None]

def phase_signals(z, cells, starts, stop):
    """Use actual command boundaries, not nominal end of last stimulus window."""
    t = z[h.T]
    mask = (t >= starts[-base.TAIL]) & (t < stop)
    assert mask.any()
    ix = np.searchsorted(t, starts[-base.TAIL:], side='left') - 1
    assert np.all(ix >= 0)
    out = {}
    for k in cells:
        v = z[h.vname(k)]
        vm = v[mask]
        tm = t[mask]
        # Sampled derivative, descriptive; stimulus contribution not removed.
        dv = np.diff(vm) / (np.diff(tm) * 1000.)
        out[k] = {'pre_stim_Vm_mV': v[ix].tolist(),
                  'Vm_range_mV': [float(vm.min()), float(vm.max())],
                  'max_sampled_dVdt_mV_per_ms': float(dv.max()),
                  'window_Vm_peak_mV': [], 'current_ranges_nA': {},
                  'pre_stim_gates': {}, 'calcium_ranges_mM': {}}
        for start in starts[-base.TAIL:]:
            # use the next pacing start, or actual phase stop, whichever is earlier
            later = [s for s in starts if s > start]
            end = min(later[0] if later else stop, stop)
            sel = (t >= start) & (t < end)
            assert sel.any()
            out[k]['window_Vm_peak_mV'].append(float(v[sel].max()))
        for suffix in CURRENTS:
            y = z[q(k, suffix)][mask]
            out[k]['current_ranges_nA'][suffix] = [float(y.min()), float(y.max())]
        for suffix in GATES:
            out[k]['pre_stim_gates'][suffix] = z[q(k, suffix)][ix].tolist()
        for suffix in CALCIUM:
            y = z[q(k, suffix)][mask]
            out[k]['calcium_ranges_mM'][suffix] = [float(y.min()), float(y.max())]
    return out

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, default=Path('.'))
    p.add_argument('--check-only', action='store_true')
    p.add_argument('--bcl', type=int, nargs='+', choices=RATES, default=RATES)
    p.add_argument('--potassium', type=float, nargs='+', choices=DOSES, default=DOSES)
    a = p.parse_args()
    rates, doses = list(dict.fromkeys(a.bcl)), list(dict.fromkeys(a.potassium))
    import myokit
    assert sha(Path(base.__file__).read_bytes()) == BASE_SCRIPT, 'CP4.7a-v2 script hash mismatch'
    raw, meta, st, parent = base.load(a.root)
    assert sha(raw) == meta['sha256'] == MODEL, 'Native model identity mismatch'
    cells = list(meta['cells'])
    assert cells == CELLS and len(st) == 145
    p4.configure(cells)
    m = myokit.parse_model(raw.decode()); m.validate()
    assert [v.qname() for v in m.states()] == meta['state_order']
    expected_k1 = dict(zip(cells, [0.0125, 0., 0., 0., 0.015]))
    constants, expected_ek = {}, {}
    for k in cells:
        vals = {}
        for suffix, expected in [('extracellular_potassium_concentration.Kc', NATIVE),
              ('intracellular_potassium_concentration.Ki',140.),
              ('extracellular_sodium_concentration.Nao',140.),
              ('intracellular_sodium_concentration.Nai',8.),
              ('extracellular_calcium_concentration.Cao',2.),
              ('acetylcholine_sensitive_current.ACh',0.),
              ('time_independent_potassium_current.g_K1',expected_k1[k]),
              ('membrane.T',310.)]:
            v = m.get(q(k,suffix)); assert v.is_literal() and not v.is_state()
            value = float(v.eval()); assert abs(value-expected)<1e-10, q(k,suffix)
            vals[suffix] = value
        assert m.get(kname(k)).unit() == myokit.parse_unit('mM')
        vals['RTONF_mV'] = float(m.get(q(k,'membrane.RTONF')).eval())
        vals['E_CaL_mV'] = float(m.get(q(k,'L_type_calcium_current.E_CaL')).eval())
        vals['IK1_rhs'] = str(m.get(q(k,'time_independent_potassium_current.i_K1')).rhs())
        constants[k] = vals
    # Verify both derived EK expressions on disposable clones. The simulated model is untouched.
    for dose in sorted(set(doses + [NATIVE])):
        probe = m.clone()
        for k in cells:
            v = probe.get(kname(k)); v.set_rhs(myokit.Number(dose,v.unit()))
        probe.validate()
        expected_ek[str(dose)] = {}
        for k in cells:
            ek = constants[k]['RTONF_mV'] * math.log(dose/140.)
            vals = [float(probe.get(q(k,s)).eval()) for s in
                    ('rapid_delayed_rectifier_potassium_current.E_K','transient_outward_potassium_current.E_K')]
            assert all(abs(v-ek)<1e-8 for v in vals), (k,dose,vals,ek)
            expected_ek[str(dose)][k] = ek
        print(f'Kc={dose:g} mM: derived EK={expected_ek[str(dose)]["AN"]:.6f} mV',flush=True)
    # h.observe uses h.SIGNALS. Append only non-constant intermediates and states.
    h.SIGNALS = list(dict.fromkeys(list(h.SIGNALS) + [q(k,s) for k in cells for s in EXTRA]))
    for name in h.SIGNALS: m.get(name)
    for ms in rates:
        base.validate_schedule(ms); assert str(ms) in parent['cases']
    print('Native identity, parent, state order, K dependency and pacing schedules verified.',flush=True)
    if a.check_only: return
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = a.root/'checkpoint_4_8b_results'; out.mkdir(exist_ok=True)
    archive = a.root/'checkpoint_4_8b_review.zip'
    # Avoid accidentally uploading an old archive after an interrupted new run.
    if archive.exists():
        raise FileExistsError(f'{archive} already exists. Rename it before rerunning.')
    report = {'status':'REVIEW_PENDING', 'checkpoint':'4.8b', 'revision':'4.8b-v1',
        'model_sha256':MODEL, 'parent_summary_sha256':base.PARENT,
        'script_sha256':sha(Path(__file__).read_bytes()), 'base_script_sha256':BASE_SCRIPT,
        'myokit':myokit.__version__, 'state_order':meta['state_order'], 'initial_state':st,
        'native_constants':constants,'expected_EK_mV':expected_ek,
        'design':{'rates_ms':rates,'Kc_mM':doses,'native_Kc_mM':NATIVE,
          'phases':[(label(x),n) for x,n in base.PHASES], 'tail_beats':base.TAIL,
          'switch_lead_ms':base.SWITCH_LEAD_MS,'solver_settings':h.SOLVERS,
          'coupling_nS':p4.G,'stimulus_nA':p4.AMP,'stimulus_width_s':p4.WIDTH,
          'sample_interval_s':h.DT,
          'limitations':['Exploratory uniform bath K steps, not clinical serum potassium or steady-state ionic homeostasis.',
            'Native IK1 has fixed -81.9 mV reversal term, and Ist and background reversal terms are fixed.',
            'Intracellular Na and K fixed; no extracellular diffusion, osmotic or electroneutrality compensation.',
            'ACh fixed at zero. Native calcium and sodium parameters unchanged.',
            '0 mV crossing counts are descriptive, not definitive AP or capture detection.',
            'Nominal last baseline/exposure stimulus window includes 10 ms after the command switch; tail signal extrema exclude that interval.'],
          'provenance':'Native values and equations from CP4.8b preflight; dose sweep is an exploratory design choice; all other numerical settings inherited from CP4.7a-v2.'},
        'cases':{},'errors':{}}
    rows=[]
    def simulate(sim, ms, dose, solver):
        p4.reset(sim, st, base.protocol(myokit,ms))
        for k in cells:
            sim.set_constant(kname(k),NATIVE); sim.set_constant(base.name(k,'ACh'),0.)
        chunks, audit = [], {}
        for i,(phase,starts,logical_end) in enumerate(base.schedule(ms)):
            phase_name=label(phase); t0=sim.time(); state=list(sim.state()); stop=base.phase_stop(ms,i)
            command=dose if i==1 else NATIVE
            for k in cells: sim.set_constant(kname(k),command)
            assert list(sim.state()) == state and sim.time() == t0
            z=h.observe(sim,stop-t0)
            first,last=round(t0/h.DT),round(stop/h.DT)
            ticks=np.rint(z[h.T]/h.DT).astype(np.int64); keep=(ticks>=first)&(ticks<last)
            assert np.all(np.abs(z[h.T]-ticks*h.DT)<1e-8)
            assert np.array_equal(ticks[keep],np.arange(first,last,dtype=np.int64))
            chunks.append({name:np.asarray(v)[keep] for name,v in z.items()})
            audit[phase_name]={'start_s':t0,'end_s':sim.time(),'start_state':state,'end_state':list(sim.state()),'Kc_mM':command,'first_stimulus_s':starts[0],'last_stimulus_s':starts[-1],'nominal_window_end_s':logical_end}
            assert abs(sim.time()-stop)<1e-10 and np.isfinite(sim.state()).all()
            print(f'{ms} ms | {dose:g} mM | {solver} | {phase_name}',flush=True)
        for u,v in [('baseline','exposure'),('exposure','washout')]:
            assert audit[u]['end_state']==audit[v]['start_state'] and audit[u]['end_s']==audit[v]['start_s']
        z={name:np.concatenate([chunk[name] for chunk in chunks]) for name in h.SIGNALS}
        assert np.all(np.diff(z[h.T])>0) and all(np.isfinite(v).all() for v in z.values())
        r=p4.summary_of(z,cells); phases={}
        for i,(phase,starts,_) in enumerate(base.schedule(ms)):
            windows=p5.windows(r,cells,starts,ms/1000); tail=windows[-base.TAIL:]
            phases[label(phase)]={'windows':windows,'tail_summary':p5.summarize(tail,cells),
                'tail_signals':phase_signals(z,cells,starts,base.phase_stop(ms,i))}
        positive=all(np.min(z[q(k,s)])>0 for k in cells for s in CALCIUM)
        return z,r,phases,audit,bool(positive)
    fig,axs=plt.subplots(len(rates)*len(doses),3,figsize=(14,2.4*len(rates)*len(doses)),squeeze=False,layout='constrained')
    for row,(ms,dose) in enumerate((ms,d) for ms in rates for d in doses):
        key=f'{ms}ms_{dose:g}mM'; print(key,flush=True)
        try:
            # Fresh simulation for each independent branch; no reuse after a solver failure.
            s=p4.sim(myokit,m,base.protocol(myokit,ms),'standard')
            z,r,ph,au,positive=simulate(s,ms,dose,'standard'); del s
            s=p4.sim(myokit,m,base.protocol(myokit,ms),'refined')
            zz,rr,ref,ar,positive_ref=simulate(s,ms,dose,'refined'); del s
            old=parent['cases'][str(ms)]['train']; new=ph['baseline']['windows']
            diff=[abs(x['AN_NH_delay_ms']-y['AN_NH_delay_ms']) for x,y in zip(old,new) if x['AN_NH_delay_ms'] is not None and y['AN_NH_delay_ms'] is not None]
            record={'BCL_ms':ms,'Kc_mM':dose,'phases':ph,'refined_phases':ref,'state_audit':au,'refined_state_audit':ar,
              'solver':p4.compare(z,zz,r,rr),'matching_window_classifications':all(p5.matching(ph[k]['windows'],ref[k]['windows']) for k in ph),
              'baseline_matches_CP4_5':p5.matching(old,new),'baseline_max_delay_difference_ms':max(diff) if diff else None,
              'positive_sampled_calcium':p4.positive(r) and p4.positive(rr) and positive and positive_ref,
              'max_gap_sum_nA':max(p4.gap(z,cells),p4.gap(zz,cells))}
            np.savez_compressed(out/(key+'.npz'),**z)
            report['cases'][key]=record
            for j,(phase,starts,_) in enumerate(base.schedule(ms)):
                name=label(phase); s=ph[name]['tail_summary']; tail=ph[name]['windows'][-base.TAIL:]; delays=clean_delays(tail,cells)
                rows.append({'case':key,'phase':name,'Kc_mM':au[name]['Kc_mM'],**s['counts'],
                  'forward_both':s['forward_both'],'median_clean_delay_ms':statistics.median(delays) if delays else None,
                  'NH_pattern':str(s['NH_pattern'])})
                t=z[h.T];lo=starts[-4];mask=(t>=lo)&(t<base.phase_stop(ms,j));ax=axs[row,j]
                for k in cells: ax.plot((t[mask]-lo)*1000,z[h.vname(k)][mask],lw=.8,label=k)
                ax.set(title=key+' '+name,xlabel='ms',ylabel='mV');ax.grid(alpha=.2)
                if row==j==0:ax.legend(ncol=5,fontsize=7)
            del z,zz
        except Exception as exc:
            # Retain diagnostic archive, never claim pass for incomplete conditions.
            import traceback
            report['errors'][key]={'error':repr(exc),'traceback':traceback.format_exc()}
            print(report['errors'][key]['traceback'],flush=True)
            for ax in axs[row]: ax.set_title(key+' FAILED'); ax.axis('off')
        (out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    report['status']='REVIEW_PENDING' if len(report['cases'])==len(rates)*len(doses) and not report['errors'] else 'INCOMPLETE_REVIEW'
    (out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    fig.savefig(out/'traces.png',dpi=115); plt.close(fig)
    fields=['case','phase','Kc_mM',*cells,'forward_both','median_clean_delay_ms','NH_pattern']
    with (out/'metrics.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    files=[out/n for n in ('summary.json','metrics.csv','traces.png')]+[Path(__file__),Path(base.__file__)]
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for f in files:z.write(f,f.name)
        z.writestr('manifest.json',json.dumps({f.name:sha(f.read_bytes()) for f in files},indent=2))
    print(f'{report["status"]}: {len(report["cases"])} completed, {len(report["errors"])} failed. Send {archive.name}. NPZ traces retained locally.',flush=True)

if __name__=='__main__':main()
