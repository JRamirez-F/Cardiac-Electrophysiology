"""CP4.4: premature excitation and state-dependent conduction in frozen CP4.3c networks.
Run in cardiac_checkpoint_4_1 with CP4.3c review ZIP (or extracted results)
and unchanged run_checkpoint_4_3b.py. Native time s, voltage mV, current nA.
Independent S1-S2 experiments start from one conditioned state per topology.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import run_checkpoint_4_3b as h

PARENT='e6ac95a72c485f255b43cac69e4f88d02a6b9e84955083f8cb1dfb7f4c2a55c8'
HELPER='c8e3a079ee960a5a0e523ea1a6142a8588f5a6d818959501fd281fcee09c87ae'
PROFILES={'1N_2nS':1,'3N_2nS':3}
MODELS={1:'3306e65d067974cc686a4da8a756caadd223d69e9e6bb74f4cc0da28ad7e6fe8',3:'418f303145a3d53d52748ffd61779935b22eaeb33b23931e6d0740b32f724e52'}
CI_MS=[60,75,90,100,110,120,130,140,150,160,175,190,200,220,240,260,280,300,325,350,400,450,500,600,700,825]
BCL=.825; OFFSET=.1; WIDTH=.001; AMP=-2.; G=2.; CONDITION=40
SPAN=OFFSET+max(CI_MS)/1000+BCL

def sha(x):return hashlib.sha256(x).hexdigest()
def load(root):
    assert sha(Path(h.__file__).read_bytes())==HELPER,'4.3b helper hash mismatch'
    names=['avn_4_3c_summary.json']+[f'AN_{n}N_NH.mmt' for n in MODELS]
    folder=root/'checkpoint_4_3c_results'
    if all((folder/n).is_file() for n in names):data={n:(folder/n).read_bytes() for n in names}
    else:
        with zipfile.ZipFile(root/'checkpoint_4_3c_review.zip') as z:
            data={n:z.read(n) for n in names}
            manifest=json.loads(z.read('manifest.json'))
            assert all(sha(z.read(k))==v for k,v in manifest.items()),'Archive manifest mismatch'
    assert sha(data[names[0]])==PARENT,'4.3c summary mismatch'
    d=json.loads(data[names[0]])
    assert d['helper_sha256']==HELPER
    for n,expected in MODELS.items():
        assert sha(data[f'AN_{n}N_NH.mmt'])==expected==d['models'][str(n)]['sha256'],'Model hash mismatch'
    for key,n in PROFILES.items():
        c=d['cases'][key]
        assert c['paced']['forward_0mV_count']==c['paced']['forward_upstroke_count']==20
        assert c['restart']['forward_0mV_count']==8
        assert all(c[p]['solver']['screen_0p1mV'] for p in ['free','paced','pause','restart'])
        assert len(c['paced']['end_state'])==29*(n+2)
    return d,data

def configure(cells):
    h.K=tuple(cells);h.C={k:40. if k in ('AN','NH') else 29. for k in cells}
    h.SIGNALS=[h.T,'network.pace']+[h.vname(k) for k in cells]+[h.gapname(k) for k in cells]+[h.iname(k) for k in cells]+[h.calname(k) for k in cells]+[h.caname(k,x) for k in cells for x in h.CA]

def protocol(myokit,ci=None,conditioning=False):
    p=myokit.Protocol()
    if conditioning:p.schedule(AMP,OFFSET,WIDTH,BCL,CONDITION)
    else:
        p.schedule(AMP,OFFSET,WIDTH)
        if ci is not None:p.schedule(AMP,OFFSET+ci/1000,WIDTH)
    return p

def sim(myokit,m,p,mode):
    s=myokit.Simulation(m,p);a,r,dt=h.SOLVERS[mode];s.set_tolerance(abs_tol=a,rel_tol=r);s.set_max_step_size(dt)
    s.set_constant('network.g_edge',G/1000);s.set_constant('network.g_mid',G/1000);return s

def reset(s,state,p):
    # Reset only BETWEEN independent experimental trials, never between S1 and S2.
    s.reset();s.set_state(state);s.set_time(0);s.set_protocol(p)

def event_window(r,cells,lo,hi):
    ev={k:[e for e in r[k]['events'] if lo<=e['cross_0_s']<hi] for k in cells}
    counts={k:len(ev[k]) for k in cells};one=all(v==1 for v in counts.values())
    ts=[ev[k][0]['cross_0_s'] for k in cells] if one else []
    ups=[ev[k][0]['upstroke_time_s'] for k in cells] if one else []
    fwd=one and all(a<b for a,b in zip(ts,ts[1:]));up=one and all(a<b for a,b in zip(ups,ups[1:]))
    return {'counts':counts,'events':ev,'forward_0mV':bool(fwd),'forward_upstroke':bool(up),'AN_NH_delay_ms':1000*(ts[-1]-ts[0]) if fwd else None,'upstroke_delay_ms':1000*(ups[-1]-ups[0]) if up else None,'stim_to_NH_ms':1000*(ts[-1]-lo) if fwd else None}

def response(z,r,cells,ci):
    s2=OFFSET+ci/1000; t=z[h.T];
    first=event_window(r,cells,OFFSET,s2);second=event_window(r,cells,s2,s2+BCL)
    second['post_S2_voltage']={}
    for k in cells:
        v=z[h.vname(k)];i=int(np.searchsorted(t,s2));j=int(np.searchsorted(t,s2+BCL));v2=v[i:j]
        if len(v2)==0:raise RuntimeError('Empty S2 window')
        _,c20=h.crossings(t,v,-20)
        second['post_S2_voltage'][k]={'pre_Vm_mV':float(v[max(0,i-1)]),'max_mV':float(v2.max()),'min_mV':float(v2.min()),'minus20_crossings_s':[float(x) for x in c20 if s2<=x<s2+BCL]}
    second['classification']='forward_both_criteria' if second['forward_0mV'] and second['forward_upstroke'] else ('forward_crossing_only' if second['forward_0mV'] else ('no_AN_0mV_crossing' if not second['counts']['AN'] else ('no_NH_0mV_crossing' if not second['counts']['NH'] else 'other_nonforward_or_multiple')))
    return first,second

def summary_of(z,cells):return {k:h.cell_metrics(z,k) for k in cells}
def compare(z,q,r,rr):return h.compare(z,q,r,rr)
def gap(z,cells):return float(np.max(np.abs(sum(z[h.gapname(k)] for k in cells))))
def positive(r):return all(x['positive_sampled_calcium'] for x in r.values())

def run(args):
    root=args.root;parent,data=load(root)
    import myokit
    models={}
    for key,n in PROFILES.items():
        meta=parent['models'][str(n)];cells=meta['cells'];configure(cells)
        m=myokit.parse_model(data[f'AN_{n}N_NH.mmt'].decode());m.validate()
        assert [x.qname() for x in m.states()]==meta['state_order']
        assert m.time().qname()==h.T
        for k in cells:assert abs(float(m.get(k+'_membrane.C').eval())*1e6-h.C[k])<1e-8
        for k in h.SIGNALS:m.get(k)
        models[key]=(m,cells,meta)
    for ci in [None,*CI_MS]:protocol(myokit,ci)
    print('Parent hashes, model state order, capacitances and protocols verified.',flush=True)
    if args.check_only:return
    out=root/'checkpoint_4_4_results';out.mkdir(exist_ok=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    report={'status':'REVIEW_PENDING','parent_summary_sha256':PARENT,'helper_sha256':HELPER,'script_sha256':sha(Path(__file__).read_bytes()),'myokit':myokit.__version__,'design':{'profiles':PROFILES,'g_edge_nS':G,'g_mid_nS':G,'conditioning_beats':CONDITION,'S1_BCL_ms':BCL*1000,'S1_time_ms':OFFSET*1000,'S1_S2_intervals_ms':CI_MS,'stimulus_nA':AMP,'width_ms':WIDTH*1000,'trial_duration_s':SPAN,'sample_interval_s':h.DT,'solvers':h.SOLVERS,'limitations':['Rabbit exploratory chains, no tissue distances or human calibration.','Independent trials begin from same standard-conditioned state; S1 and S2 are continuous.','0 mV crossing screen is not equivalent to definitive regenerative capture or clinical ERP.','S2 window extends one baseline cycle; S1-only control checks for late events and minimum interval separation.','Maximum slope/current estimates use sampled finite differences; stimulus-edge residual can be inaccurate.','No escape mechanism added.']},'profiles':{}}
    fig,ax=plt.subplots(len(PROFILES),2,figsize=(11,6),layout='constrained')
    ftrace,at=plt.subplots(len(PROFILES),4,figsize=(15,5.5),layout='constrained')
    for row,(key,(m,cells,meta)) in enumerate(models.items()):
        configure(cells);print('Conditioning',key,flush=True)
        a=sim(myokit,m,protocol(myokit,conditioning=True),'standard');a.set_state(parent['cases'][key]['paced']['end_state'])
        a.run((CONDITION-2)*BCL,log=myokit.LOG_NONE);st0=list(a.state());z0=h.observe(a,BCL);st1=list(a.state());z1=h.observe(a,BCL);st2=list(a.state())
        r0=summary_of(z0,cells);r1=summary_of(z1,cells)
        w0=event_window(r0,cells,float(z0[h.T][0]),a.time()-BCL);w1=event_window(r1,cells,float(z1[h.T][0]),a.time())
        cond={'state_before_last_two':st0,'state_before_last':st1,'state_after_last':st2,'state_order':meta['state_order'],'last_two_windows':[w0,w1],'phase_matched_delta':{k:float(b-c) for k,b,c in zip(meta['state_order'],st2,st1)},'positive_sampled_calcium':positive(r0) and positive(r1)}
        assert w0['forward_0mV'] and w1['forward_0mV'] and w0['forward_upstroke'] and w1['forward_upstroke'],'Conditioning failed'
        b=sim(myokit,m,protocol(myokit),'refined')
        p=protocol(myokit);reset(a,st2,p);reset(b,st2,p);z=h.observe(a,SPAN);q=h.observe(b,SPAN);r=summary_of(z,cells);rr=summary_of(q,cells)
        w=event_window(r,cells,OFFSET,OFFSET+min(CI_MS)/1000);late=event_window(r,cells,OFFSET+min(CI_MS)/1000,SPAN)
        control={'before_earliest_S2':w,'late':late,'solver':compare(z,q,r,rr),'positive_sampled_calcium':positive(r) and positive(rr),'max_gap_sum_nA':gap(z,cells)}
        assert w['forward_0mV'] and w['forward_upstroke'] and not any(late['counts'].values()) and control['solver']['screen_0p1mV'],'S1-only control invalid: S2 window could contain S1 activity'
        np.savez_compressed(out/f'{key}_S1_only.npz',**z)
        result={'model_sha256':meta['sha256'],'conditioning':cond,'S1_only':control,'trials':{}}
        for ci in CI_MS:
            print(key,'S1-S2',ci,'ms',flush=True)
            p=protocol(myokit,ci);reset(a,st2,p);reset(b,st2,p);z=h.observe(a,SPAN);q=h.observe(b,SPAN);r=summary_of(z,cells);rr=summary_of(q,cells)
            first,second=response(z,r,cells,ci);f2,s2=response(q,rr,cells,ci)
            trial={'S1':first,'S2':second,'refined_S1':f2,'refined_S2':s2,'solver':compare(z,q,r,rr),'matching_S2_classification':second['classification']==s2['classification'] and second['counts']==s2['counts'] and second['forward_upstroke']==s2['forward_upstroke'],'positive_sampled_calcium':positive(r) and positive(rr),'max_gap_sum_nA':gap(z,cells),'end_state':list(a.state()),'refined_end_state':list(b.state())}
            result['trials'][str(ci)]=trial
            np.savez_compressed(out/f'{key}_CI{ci}.npz',**z)
            if ci in (90,150,250,825) or ci==240:
                chosen=(90,150,240,825)
                if ci in chosen:
                    j=chosen.index(ci);t=(z[h.T]-OFFSET)*1000;mask=(t>=-10)&(t<=ci+350)
                    for i,k in enumerate(cells):at[row,j].plot(t[mask],z[h.vname(k)][mask],lw=.9,label=k)
                    at[row,j].axvline(ci,color='k',ls=':',lw=.8);at[row,j].set(title=f'{key}, CI {ci} ms',xlabel='Time from S1 (ms)',ylabel='Vm (mV)');at[row,j].grid(alpha=.2)
                    if j==0:at[row,j].legend(fontsize=7)
        vals=[result['trials'][str(ci)]['S2'] for ci in CI_MS]
        ax[row,0].plot(CI_MS,[v['AN_NH_delay_ms'] if v['forward_0mV'] else np.nan for v in vals],'.-',label='0 mV crossing');ax[row,0].plot(CI_MS,[v['upstroke_delay_ms'] if v['forward_upstroke'] else np.nan for v in vals],'.--',label='Max upstroke');ax[row,0].set(title=key,xlabel='S1–S2 interval (ms)',ylabel='AN–NH delay (ms)');ax[row,0].legend(fontsize=8);ax[row,0].grid(alpha=.2)
        matrix=np.array([[v['counts'][k] for v in vals] for k in cells]);im=ax[row,1].imshow(matrix,aspect='auto',vmin=0,vmax=max(1,int(matrix.max())),cmap='viridis');ax[row,1].set_yticks(range(len(cells)),cells);ax[row,1].set_xticks(range(len(CI_MS)),CI_MS,rotation=90,fontsize=7);ax[row,1].set(title='S2 upward 0 mV crossings',xlabel='S1–S2 interval (ms)');fig.colorbar(im,ax=ax[row,1],shrink=.8)
        report['profiles'][key]=result
        (out/'avn_4_4_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    fig.savefig(out/'avn_4_4_restitution.png',dpi=150);ftrace.savefig(out/'avn_4_4_traces.png',dpi=140);plt.close('all')
    files=[out/'avn_4_4_summary.json',out/'avn_4_4_restitution.png',out/'avn_4_4_traces.png',Path(__file__)]
    with zipfile.ZipFile(root/'checkpoint_4_4_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in files:z.write(p,p.name)
        z.writestr('manifest.json',json.dumps({p.name:sha(p.read_bytes()) for p in files},indent=2))
    print('Send checkpoint_4_4_review.zip; keep NPZ files locally.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--check-only',action='store_true');run(p.parse_args())
