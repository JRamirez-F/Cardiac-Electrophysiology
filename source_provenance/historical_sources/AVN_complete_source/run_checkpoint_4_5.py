"""CP4.5: sustained rate-dependent AV transmission and recovery.
Uses unchanged CP4.3c five-cell chain and CP4.4 conditioned state.
All branches independent; rate train and recovery continuous within a branch.
Units: seconds, mV, nA, uS; conductances in nS in reports.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import run_checkpoint_4_4 as p4
import run_checkpoint_4_3b as h

PARENT='a7978095dd824ef23f44f9476b9505e1935580b05c106921fa22829986a3d76e'
SCRIPT4='95083559dfbb8a5b979822721fd3eab886b6a7dd2ba26fa460488c4b383ae01d'
KEY='3N_2nS'
RATES=[825,600,500,400,325,275,250,225,200,190,175,160,150,125]
N=40; TAIL=20; REC=8

def sha(b):return hashlib.sha256(b).hexdigest()

def load(root):
    assert sha(Path(p4.__file__).read_bytes())==SCRIPT4,'CP4.4 script hash mismatch'
    prior,data=p4.load(root)
    f=root/'checkpoint_4_4_results'/'avn_4_4_summary.json'
    if f.is_file():b=f.read_bytes()
    else:
        with zipfile.ZipFile(root/'checkpoint_4_4_review.zip') as z:
            mf=json.loads(z.read('manifest.json'));assert all(sha(z.read(k))==v for k,v in mf.items()),'CP4.4 archive mismatch'
            b=z.read(f.name)
    assert sha(b)==PARENT,'CP4.4 summary mismatch'
    d=json.loads(b);assert d['parent_summary_sha256']==p4.PARENT and d['helper_sha256']==p4.HELPER and d['script_sha256']==SCRIPT4
    for k,v in d['profiles'].items():
        assert v['S1_only']['solver']['screen_0p1mV'] and not any(v['S1_only']['late']['counts'].values())
        assert all(t['solver']['screen_0p1mV'] and t['matching_S2_classification'] and t['positive_sampled_calcium'] for t in v['trials'].values())
    v=d['profiles'][KEY];meta=prior['models']['3'];assert v['model_sha256']==meta['sha256']
    st=v['conditioning']['state_after_last'];assert len(st)==145 and v['conditioning']['state_order']==meta['state_order'] and np.isfinite(st).all()
    return data['AN_3N_NH.mmt'],meta,st,d

def schedule(bcl):
    first=p4.OFFSET;last=first+(N-1)*bcl; end=first+N*bcl
    rec_first=last+p4.BCL;stop=rec_first+REC*p4.BCL
    # 825 ms from the last rapid stimulus to first recovery stimulus.
    return first,last,end,rec_first,stop

def make_protocol(myokit,bcl):
    first,last,end,rf,stop=schedule(bcl);p=myokit.Protocol()
    p.schedule(p4.AMP,first,p4.WIDTH,bcl,N);p.schedule(p4.AMP,rf,p4.WIDTH,p4.BCL,REC)
    return p

def windows(r,cells,starts,bcl):
    out=[]
    for t in starts:
        w=p4.event_window(r,cells,float(t),float(t+bcl));w['stim_s']=float(t)
        # Preserve event times and multiplicity, but keep only compact per-window diagnostics.
        for k in cells:
            w['events'][k]=[{q:e[q] for q in ('cross_0_s','upstroke_time_s','peak_mV','amplitude_mV','max_sampled_dVdt_mV_ms','intrinsic_residual_mV_ms','gap_contribution_mV_ms','INa_at_upstroke_nA','ICaL_at_upstroke_nA')} for e in w['events'][k]]
        out.append(w)
    return out

def summarize(w,cells):
    counts={k:sum(a['counts'][k] for a in w) for k in cells}
    forward=[a['AN_NH_delay_ms'] for a in w if a['forward_0mV'] and a['forward_upstroke']]
    pattern=[a['counts']['NH'] for a in w]
    # Within-stimulus-window association is descriptive, not a causal mapping if
    # latency exceeds the BCL or multiple crossings occur.
    runs=[];cur=[]
    for i,a in enumerate(w):
        if a['forward_0mV'] and a['forward_upstroke']:
            cur.append(a['AN_NH_delay_ms'])
        elif a['counts']['AN']==1 and a['counts']['NH']==0:
            if cur:runs.append({'end_block_window':i+1,'preceding_clean_delays_ms':cur,'increasing_delays':len(cur)>=2 and all(b>a for a,b in zip(cur,cur[1:]))})
            cur=[]
        else:cur=[]
    return {'windows':len(w),'counts':counts,'forward_both':len(forward),'NH_pattern':pattern,'AN_pattern':[a['counts']['AN'] for a in w],'clean_delay_range_ms':[min(forward),max(forward)] if forward else None,'candidate_decremental_runs_before_block':runs}

def matching(a,b):
    return len(a)==len(b) and all(x['counts']==y['counts'] and x['forward_0mV']==y['forward_0mV'] and x['forward_upstroke']==y['forward_upstroke'] for x,y in zip(a,b))

def select(z,lo,hi):
    t=z[h.T];mask=(t>=lo)&(t<hi);return {k:v[mask] for k,v in z.items()}

def run(args):
    raw,meta,st,parent=load(args.root)
    import myokit
    cells=meta['cells'];p4.configure(cells);m=myokit.parse_model(raw.decode());m.validate()
    assert [v.qname() for v in m.states()]==meta['state_order'] and m.time().qname()==h.T
    for k in cells:assert abs(float(m.get(k+'_membrane.C').eval())*1e6-h.C[k])<1e-8
    for k in h.SIGNALS:m.get(k)
    for ms in RATES:make_protocol(myokit,ms/1000)
    print('Parent hashes, 145 states, capacitances and protocols verified.',flush=True)
    if args.check_only:return
    out=args.root/'checkpoint_4_5_results';out.mkdir(exist_ok=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    report={'status':'REVIEW_PENDING','parent_summary_sha256':PARENT,'parent_model_sha256':meta['sha256'],'helper_sha256':p4.HELPER,'cp4_4_script_sha256':SCRIPT4,'script_sha256':sha(Path(__file__).read_bytes()),'myokit':myokit.__version__,'state_order':meta['state_order'],'initial_state':st,'design':{'profile':KEY,'edge_nS':p4.G,'mid_nS':p4.G,'BCL_ms':RATES,'train_beats':N,'tail_beats':TAIL,'recovery_beats':REC,'recovery_BCL_ms':p4.BCL*1000,'stimulus_nA':p4.AMP,'width_ms':p4.WIDTH*1000,'offset_s':p4.OFFSET,'sample_interval_s':h.DT,'solvers':h.SOLVERS,'limitations':['Independent rate branches from same CP4.4 standard-conditioned state; no reset within a branch.','40 stimuli are a finite rate challenge, not necessarily steady state.','Counts and per-window order are descriptive; crossings may belong to earlier stimuli at high rates; no definitive causal assignment.','Wenckebach candidates require waveform and event review, not just output ratios.','AN directly stimulated; AN excitation failure must be distinguished from nodal block.','No clinically calibrated human delay or refractory period.']},'cases':{}}
    f,ax=plt.subplots(len(RATES),2,figsize=(13,2.1*len(RATES)),layout='constrained')
    # Compile only twice, then reuse simulations across independent branches.
    a=p4.sim(myokit,m,make_protocol(myokit,RATES[0]/1000),'standard');b=p4.sim(myokit,m,make_protocol(myokit,RATES[0]/1000),'refined')
    for i,ms in enumerate(RATES):
        bcl=ms/1000;first,last,end,rf,stop=schedule(bcl);p=make_protocol(myokit,bcl)
        print(f'BCL {ms} ms ({60000/ms:.1f} bpm)',flush=True)
        p4.reset(a,st,p);p4.reset(b,st,p)
        # Continuous integration split at train end solely for state audit.
        z1=h.observe(a,end);q1=h.observe(b,end);se=list(a.state());re=list(b.state());ta=a.time();tb=b.time()
        z2=h.observe(a,stop-end);q2=h.observe(b,stop-end)
        assert ta==end and tb==end
        z={k:np.concatenate([z1[k],z2[k]]) for k in h.SIGNALS};q={k:np.concatenate([q1[k],q2[k]]) for k in h.SIGNALS}
        assert np.all(np.diff(z[h.T])>0) and np.all(np.diff(q[h.T])>0),'Nonmonotonic log time'
        r=p4.summary_of(z,cells);rr=p4.summary_of(q,cells)
        w=windows(r,cells,[first+j*bcl for j in range(N)],bcl);wr=windows(rr,cells,[first+j*bcl for j in range(N)],bcl)
        rw=windows(r,cells,[rf+j*p4.BCL for j in range(REC)],p4.BCL);rrw=windows(rr,cells,[rf+j*p4.BCL for j in range(REC)],p4.BCL)
        inter=p4.event_window(r,cells,end,rf);inter_ref=p4.event_window(rr,cells,end,rf)
        result={'train':w,'refined_train':wr,'recovery':rw,'refined_recovery':rrw,'train_summary':summarize(w,cells),'tail_summary':summarize(w[-TAIL:],cells),'recovery_summary':summarize(rw,cells),'between_train_and_recovery':inter,'refined_between':inter_ref,'solver':p4.compare(z,q,r,rr),'matching_window_classifications':matching(w,wr) and matching(rw,rrw) and matching([inter],[inter_ref]),'positive_sampled_calcium':p4.positive(r) and p4.positive(rr),'max_gap_sum_nA':p4.gap(z,cells),'state_at_train_end':se,'refined_state_at_train_end':re,'end_state':list(a.state()),'refined_end_state':list(b.state()),'time_s':{'train_start':first,'last_train_stimulus':last,'train_end':end,'first_recovery_stimulus':rf,'end':stop}}
        report['cases'][str(ms)]=result
        # Keep standard recordings local and show final ten train beats / all recovery.
        np.savez_compressed(out/f'BCL{ms}.npz',**z)
        for j,(lo,hi,origin,title) in enumerate([(first+(N-10)*bcl,end,first+(N-10)*bcl,'last 10 stimuli'),(end,stop,rf,'recovery')]):
            zz=select(z,lo,hi);tt=(zz[h.T]-origin)*1000
            for k in cells:ax[i,j].plot(tt,zz[h.vname(k)],lw=.85,label=k)
            if j==0:
                for n in range(10):ax[i,j].axvline(n*ms,ls=':',lw=.5,color='grey')
            else:
                for n in range(REC):ax[i,j].axvline(n*825,ls=':',lw=.5,color='grey')
            ax[i,j].set(title=f'BCL {ms} ms | {title}',xlabel='Time (ms)',ylabel='Vm (mV)');ax[i,j].grid(alpha=.15)
            if i==0:ax[i,j].legend(ncol=len(cells),fontsize=7)
        (out/'avn_4_5_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    f.savefig(out/'avn_4_5_traces.png',dpi=115);plt.close(f)
    fig,ax=plt.subplots(2,1,figsize=(10,7),layout='constrained')
    for k in cells:ax[0].plot(RATES,[report['cases'][str(ms)]['tail_summary']['counts'][k]/TAIL for ms in RATES],'.-',label=k)
    ax[0].set(xlabel='BCL (ms)',ylabel='Crossings per stimulus window',title='Last 20 train windows');ax[0].legend();ax[0].grid(alpha=.2)
    for i,ms in enumerate(RATES):
        vals=[w['AN_NH_delay_ms'] if w['forward_0mV'] and w['forward_upstroke'] else np.nan for w in report['cases'][str(ms)]['train']]
        ax[1].plot(np.arange(1,N+1),vals,'.-',lw=.8,label=str(ms))
    ax[1].set(xlabel='Stimulus index',ylabel='AN–NH crossing delay (ms)',title='Clean within-window forward responses');ax[1].legend(ncol=4,fontsize=8);ax[1].grid(alpha=.2)
    fig.savefig(out/'avn_4_5_rate_dependence.png',dpi=140);plt.close(fig)
    # Focused reproduction of CP4.4's secondary N2 crossing, without changing equations.
    p=p4.protocol(myokit,175);p4.reset(a,st,p);p4.reset(b,st,p);z=h.observe(a,p4.SPAN);q=h.observe(b,p4.SPAN);r=p4.summary_of(z,cells);rr=p4.summary_of(q,cells);s1,s2=p4.response(z,r,cells,175);_,sr=p4.response(q,rr,cells,175)
    report['CI175_replay']={'S2':s2,'refined_S2':sr,'solver':p4.compare(z,q,r,rr),'positive_sampled_calcium':p4.positive(r) and p4.positive(rr),'matches_parent_crossing_counts':s2['counts']==parent['profiles'][KEY]['trials']['175']['S2']['counts']}
    np.savez_compressed(out/'CI175_replay.npz',**z)
    t=(z[h.T]-(p4.OFFSET+.175))*1000;mask=(t>=-10)&(t<=160)
    fig,ax=plt.subplots(3,1,figsize=(10,8),sharex=True,layout='constrained')
    for k in cells:ax[0].plot(t[mask],z[h.vname(k)][mask],label=k)
    ax[0].axhline(0,color='grey',lw=.6);ax[0].legend();ax[0].set_ylabel('Vm (mV)')
    ax[1].plot(t[mask],z[h.calname('N2')][mask],label='N2 ICaL');ax[1].plot(t[mask],z[h.gapname('N2')][mask],label='N2 net outward gap current');ax[1].legend();ax[1].set_ylabel('Current (nA)')
    ax[2].plot(t[mask],z[h.caname('N2','Cai')][mask]*1e6,label='N2 Cai');ax[2].set(xlabel='Time from S2 (ms)',ylabel='Cai (nM)');ax[2].legend()
    for x in ax:x.axvline(0,color='grey',ls=':');x.grid(alpha=.2)
    fig.savefig(out/'avn_4_5_CI175.png',dpi=150);plt.close(fig)
    (out/'avn_4_5_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    files=[out/n for n in ('avn_4_5_summary.json','avn_4_5_traces.png','avn_4_5_rate_dependence.png','avn_4_5_CI175.png')]+[Path(__file__)]
    with zipfile.ZipFile(args.root/'checkpoint_4_5_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in files:z.write(p,p.name)
        z.writestr('manifest.json',json.dumps({p.name:sha(p.read_bytes()) for p in files},indent=2))
    print('Send checkpoint_4_5_review.zip; keep NPZ files locally.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--check-only',action='store_true');run(p.parse_args())
