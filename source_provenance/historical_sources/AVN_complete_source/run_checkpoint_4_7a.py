"""CP4.7a: native cholinergic modulation of the frozen five-cell AV chain.
Same rabbit ionic model, 2 nS coupling, no extra signaling equations.
Independent dose/rate branches; baseline, exposure and washout continuous.
Native units s, mV, nA, mM. ACh doses reported in uM.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import run_checkpoint_4_5 as p5
import run_checkpoint_4_4 as p4
import run_checkpoint_4_3b as h

PARENT='12c03df4299abc27b6bba862317af7df9eb923a09c547f0af47f38417cbf53fd'
SCRIPT5='2a025a031a4b13526187e94cc8ef53e1f6be6119b17be1bb3ea19213bb01dcf0'
RATES=[825,325,225]; DOSES=[0.,.1,.35,1.]
PHASES=[('baseline',40),('ACh',24),('washout',24)]
TAIL=8

def sha(b):return hashlib.sha256(b).hexdigest()
def load(root):
    assert sha(Path(p5.__file__).read_bytes())==SCRIPT5,'4.5 script hash mismatch'
    raw,meta,st,old=p5.load(root)
    f=root/'checkpoint_4_5_results'/'avn_4_5_summary.json'
    if f.is_file():b=f.read_bytes()
    else:
        with zipfile.ZipFile(root/'checkpoint_4_5_review.zip') as z:
            mf=json.loads(z.read('manifest.json'));assert all(sha(z.read(k))==v for k,v in mf.items()),'4.5 archive mismatch'
            b=z.read(f.name)
    assert sha(b)==PARENT,'4.5 summary hash mismatch'
    d=json.loads(b);assert d['script_sha256']==SCRIPT5 and d['parent_model_sha256']==meta['sha256']
    assert d['initial_state']==st and d['state_order']==meta['state_order']
    assert all(c['solver']['screen_0p1mV'] and c['matching_window_classifications'] and c['positive_sampled_calcium'] and c['recovery_summary']['forward_both']==8 for c in d['cases'].values())
    assert d['CI175_replay']['solver']['screen_0p1mV'] and d['CI175_replay']['matches_parent_crossing_counts']
    return raw,meta,st,d

def name(k,var):return k+'_acetylcholine_sensitive_current.'+var

def schedule(ms):
    j=0;out=[]
    for phase,n in PHASES:
        starts=[(100+i*ms)/1000 for i in range(j,j+n)]
        out.append((phase,starts,(100+(j+n)*ms)/1000));j+=n
    return out

def protocol(myokit,ms):
    p=myokit.Protocol();p.schedule(p4.AMP,p4.OFFSET,p4.WIDTH,ms/1000,sum(n for _,n in PHASES));return p

def continuous(s,st,p,cells,ms,dose):
    p4.reset(s,st,p);zs=[];audit={}
    for phase,starts,end in schedule(ms):
        before=list(s.state());t0=s.time();command=dose if phase=='ACh' else 0.
        for k in cells:s.set_constant(name(k,'ACh'),command/1000) # uM -> mM
        assert list(s.state())==before and s.time()==t0,'Constant change altered state/time'
        z=h.observe(s,end-t0);zs.append(z)
        audit[phase]={'start_s':t0,'end_s':s.time(),'ACh_uM':command,'start_state':before,'end_state':list(s.state())}
        assert abs(s.time()-end)<1e-10
    for (a,_),(b,_) in zip(PHASES,PHASES[1:]):assert audit[a]['end_state']==audit[b]['start_state'] and audit[a]['end_s']==audit[b]['start_s']
    z={k:np.concatenate([q[k] for q in zs]) for k in h.SIGNALS}
    assert np.all(np.diff(z[h.T])>0),'Nonmonotonic log time'
    return z,audit

def phase_metrics(z,r,cells,ms):
    out={};t=z[h.T]
    for phase,starts,end in schedule(ms):
        w=p5.windows(r,cells,starts,ms/1000);tail=w[-TAIL:]
        # Last eight complete windows; sampled currents and voltages, not an equilibrium claim.
        mask=(t>=starts[-TAIL])&(t<end)
        assert np.any(mask)
        per={}
        for k in cells:
            v=z[h.vname(k)];i=z[name(k,'i_ACh')][mask];ca=z[h.caname(k,'Cai')][mask]
            pre=[float(v[max(0,np.searchsorted(t,x,side='left')-1)]) for x in starts[-TAIL:]]
            per[k]={'pre_stim_Vm_mV':pre,'Vm_range_mV':[float(v[mask].min()),float(v[mask].max())],'IKACh_range_nA':[float(i.min()),float(i.max())],'Cai_range_nM':[float(ca.min()*1e6),float(ca.max()*1e6)]}
        out[phase]={'windows':w,'summary':p5.summarize(w,cells),'tail_summary':p5.summarize(tail,cells),'tail_signals':per}
    return out

def run(args):
    raw,meta,st,parent=load(args.root)
    import myokit
    cells=meta['cells'];p4.configure(cells);h.SIGNALS += [name(k,'i_ACh') for k in cells]
    m=myokit.parse_model(raw.decode());m.validate();assert [v.qname() for v in m.states()]==meta['state_order']
    constants={}
    for k in cells:
        assert abs(float(m.get(k+'_membrane.C').eval())*1e6-h.C[k])<1e-8
        constants[k]={v:float(m.get(name(k,v)).eval()) for v in ['ACh','K_ACh','g_ACh_max']}
        assert constants[k]['ACh']==0 and abs(constants[k]['K_ACh']-.00035)<1e-12 and abs(constants[k]['g_ACh_max']-.0198)<1e-12
    for q in h.SIGNALS:m.get(q)
    for ms in RATES:protocol(myokit,ms)
    print('Parent hashes, native ACh constants, 145-state order and protocols verified.',flush=True)
    if args.check_only:return
    out=args.root/'checkpoint_4_7a_results';out.mkdir(exist_ok=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    report={'status':'REVIEW_PENDING','parent_summary_sha256':PARENT,'parent_model_sha256':meta['sha256'],'script_sha256':sha(Path(__file__).read_bytes()),'cp4_5_script_sha256':SCRIPT5,'myokit':myokit.__version__,'state_order':meta['state_order'],'initial_state':st,'native_constants':constants,'design':{'BCL_ms':RATES,'ACh_uM':DOSES,'phases':PHASES,'tail_beats':TAIL,'edge_nS':p4.G,'mid_nS':p4.G,'stimulus_nA':p4.AMP,'width_s':p4.WIDTH,'offset_s':p4.OFFSET,'sample_interval_s':h.DT,'solvers':h.SOLVERS,'limitations':['Native ACh concentration input, not a human clinical dose-response. Same bath command applied to all five cells.','ACh concentration steps at scheduled stimulus times; no new receptor kinetics or signaling pathways. Native voltage-dependent gates retained.','Finite exposure and washout; not proof of full adaptation.','Crossing counts and within-window delays are descriptive, not definitive AP/capture classification.','No escape mechanism, no human AV delay calibration.']},'cases':{}}
    a=p4.sim(myokit,m,protocol(myokit,RATES[0]),'standard');b=p4.sim(myokit,m,protocol(myokit,RATES[0]),'refined')
    fig,ax=plt.subplots(len(RATES)*len(DOSES),3,figsize=(14,2.1*len(RATES)*len(DOSES)),layout='constrained')
    for row,(ms,dose) in enumerate((ms,d) for ms in RATES for d in DOSES):
        key=f'{ms}ms_{dose:g}uM';print(key,flush=True);p=protocol(myokit,ms)
        z,au=continuous(a,st,p,cells,ms,dose);q,ar=continuous(b,st,p,cells,ms,dose)
        r=p4.summary_of(z,cells);rr=p4.summary_of(q,cells)
        metrics=phase_metrics(z,r,cells,ms);ref=phase_metrics(q,rr,cells,ms)
        # compare baseline to exact CP4.5 40-beat control classification and delays
        old=parent['cases'][str(ms)]['train'];new=metrics['baseline']['windows']
        diffs=[abs(x['AN_NH_delay_ms']-y['AN_NH_delay_ms']) for x,y in zip(old,new) if x['AN_NH_delay_ms'] is not None and y['AN_NH_delay_ms'] is not None]
        report['cases'][key]={'BCL_ms':ms,'ACh_uM':dose,'phases':metrics,'refined_phases':ref,'state_audit':au,'refined_state_audit':ar,'solver':p4.compare(z,q,r,rr),'matching_window_classifications':all(p5.matching(metrics[k]['windows'],ref[k]['windows']) for k,_ in PHASES),'baseline_matches_CP4_5':p5.matching(old,new),'baseline_max_delay_difference_ms':max(diffs) if diffs else None,'positive_sampled_calcium':p4.positive(r) and p4.positive(rr),'max_gap_sum_nA':max(p4.gap(z,cells),p4.gap(q,cells))}
        np.savez_compressed(out/f'{key}.npz',**z)
        for j,(phase,starts,end) in enumerate(schedule(ms)):
            t=z[h.T];lo=starts[-4];mask=(t>=lo)&(t<end)
            for k in cells:ax[row,j].plot((t[mask]-lo)*1000,z[h.vname(k)][mask],lw=.8,label=k)
            ax[row,j].set(title=f'{key} | {phase}',xlabel='Time (ms)',ylabel='Vm (mV)');ax[row,j].grid(alpha=.15)
            if row==j==0:ax[row,j].legend(ncol=5,fontsize=7)
        (out/'avn_4_7a_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    fig.savefig(out/'avn_4_7a_traces.png',dpi=115);plt.close(fig)
    fig,ax=plt.subplots(len(RATES),2,figsize=(10,9),layout='constrained')
    for row,ms in enumerate(RATES):
        for phase,_ in PHASES:
            cases=[report['cases'][f'{ms}ms_{d:g}uM']['phases'][phase]['tail_summary'] for d in DOSES]
            ax[row,0].plot(DOSES,[c['counts']['NH']/TAIL for c in cases],'.-',label=phase)
            ax[row,1].plot(DOSES,[np.mean(c['clean_delay_range_ms']) if c['clean_delay_range_ms'] else np.nan for c in cases],'.-',label=phase)
        ax[row,0].set(title=f'BCL {ms} ms',xlabel='ACh command (uM)',ylabel='NH crossings / stimulus');ax[row,1].set(xlabel='ACh command (uM)',ylabel='Midrange clean delay (ms)')
        for a1 in ax[row]:a1.legend();a1.grid(alpha=.2)
    fig.savefig(out/'avn_4_7a_dose_response.png',dpi=135);plt.close(fig)
    files=[out/n for n in ('avn_4_7a_summary.json','avn_4_7a_traces.png','avn_4_7a_dose_response.png')]+[Path(__file__)]
    with zipfile.ZipFile(args.root/'checkpoint_4_7a_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in files:z.write(f,f.name)
        z.writestr('manifest.json',json.dumps({f.name:sha(f.read_bytes()) for f in files},indent=2))
    print('Send checkpoint_4_7a_review.zip; keep NPZ files locally.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--check-only',action='store_true');run(p.parse_args())
