"""CP4.3b: asymmetric coupling, sustained loading, pause/restart.
Requires checkpoint_4_3a_review.zip or extracted checkpoint_4_3a_results.
No native ionic parameter changes. Native time s, voltage mV, current nA.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
PARENT='7c9c72849d40794d349675d33d33ada0844ec35394567cd19811b1bece408f34'
MODEL='ecefd22882bf5594b08087cffaa45269bc88ecc08c88922687d2c396b98d458b'
K=('AN','N','NH'); C={'AN':40.,'N':29.,'NH':40.}; T='network.time'
DT=.0001; BCL=.825; OFFSET=.1; WIDTH=.001; AMP=-2.
ADAPT=50.; FREE=10.; PACED=OFFSET+20*BCL; PAUSE=20.; RESTART=OFFSET+8*BCL
SOLVERS={'standard':(1e-9,1e-8,.001),'refined':(1e-11,1e-10,.0001)}
CA=('Cai','Casub','Ca_up','Ca_rel')
CASES=[(1,1),(1.25,1.25),(1.5,1.5),(1.75,1.75),(2,2),(2.25,2.25),(2.5,2.5),(5,5),(1.25,2),(2,1.25),(1.5,2.5),(2.5,1.5),(2,5),(5,2)]
def sha(b):return hashlib.sha256(b).hexdigest()
def load(root):
    p=root/'checkpoint_4_3a_results'; names=['avn_4_3a_summary.json','AN_N_NH_candidate.mmt']
    if all((p/n).is_file() for n in names): b,c=[(p/n).read_bytes() for n in names]
    else:
        with zipfile.ZipFile(root/'checkpoint_4_3a_review.zip') as z:b,c=[z.read(n) for n in names]
    if sha(b)!=PARENT or sha(c)!=MODEL:raise RuntimeError('4.3a parent hash mismatch')
    d=json.loads(b);assert d['candidate_sha256']==MODEL
    code=c.decode().replace('\r\n','\n')
    changes=[('g = 0 [uS]\n    in [uS]','g_in = 0 [uS]\n    in [uS]\ng_out = 0 [uS]\n    in [uS]'),('network.g * (AN_membrane.V - N_membrane.V)','network.g_in * (AN_membrane.V - N_membrane.V)'),('network.g * (N_membrane.V - AN_membrane.V)','network.g_in * (N_membrane.V - AN_membrane.V)'),('network.g * (N_membrane.V - NH_membrane.V)','network.g_out * (N_membrane.V - NH_membrane.V)'),('network.g * (NH_membrane.V - N_membrane.V)','network.g_out * (NH_membrane.V - N_membrane.V)')]
    for a,b in changes:
        assert code.count(a)==1,a;code=code.replace(a,b)
    assert 'network.g *' not in code
    return code,changes

def protocol(myokit):
    p=myokit.Protocol();p.schedule(AMP,ADAPT+FREE+OFFSET,WIDTH,BCL,20);p.schedule(AMP,ADAPT+FREE+PACED+PAUSE+OFFSET,WIDTH,BCL,8);return p

def sim(myokit,m,g,mode):
    s=myokit.Simulation(m,protocol(myokit));a,r,h=SOLVERS[mode];s.set_tolerance(abs_tol=a,rel_tol=r);s.set_max_step_size(h);s.set_constant('network.g_in',g[0]/1000);s.set_constant('network.g_out',g[1]/1000);return s

def vname(k):return k+'_membrane.V'
def caname(k,x):return k+'_intracellular_calcium_concentration.'+x
def iname(k):return k+'_fast_sodium_current.i_Na'
def calname(k):return k+'_L_type_calcium_current.i_CaL'
def gapname(k):return 'network.i_'+k
SIGNALS=[T,'network.pace']+[vname(k) for k in K]+[gapname(k) for k in K]+[iname(k) for k in K]+[calname(k) for k in K]+[caname(k,x) for k in K for x in CA]
def observe(s,span):
    z=s.run(span,log=SIGNALS,log_interval=DT).npview();z={k:np.asarray(z[k],dtype=float) for k in SIGNALS}
    if not all(np.isfinite(v).all() for v in z.values()) or not np.isfinite(s.state()).all():raise RuntimeError('Nonfinite recording')
    return z

def crossings(t,v,level):
    i=np.flatnonzero((v[:-1]<level)&(v[1:]>=level));return i,t[i]+(level-v[i])*(t[i+1]-t[i])/(v[i+1]-v[i])

def cell_metrics(z,k):
    t=z[T];v=z[vname(k)];idx,c=crossings(t,v,0);_,c20=crossings(t,v,-20);dv=np.diff(v)/np.diff(t)/1000
    calcium={x:[float(z[caname(k,x)].min()),float(z[caname(k,x)].max())] for x in CA}
    events=[]
    for j,tc in enumerate(c):
        lo=max(t[0],tc-.03,c[j-1]+.001 if j else t[0]);hi=min(t[-1],tc+.01,c[j+1] if j+1<len(c) else t[-1]);a=int(np.searchsorted(t,lo));b=min(len(dv),int(np.searchsorted(t,hi)))
        if b<=a:continue
        i=a+int(np.argmax(dv[a:b])); tm=(t[i]+t[i+1])/2
        # Mean edge current across the sampled derivative interval. Inward positive contribution.
        gap=-1000*float((z[gapname(k)][i]+z[gapname(k)][i+1])/2)/C[k]
        stim=-1000*float((z['network.pace'][i]+z['network.pace'][i+1])/2)/C[k] if k=='AN' else 0.
        # Finite difference residual, not an exact decomposition at a stimulus edge.
        intrinsic=float(dv[i])-gap-stim
        before=v[np.searchsorted(t,max(t[0],tc-.05)):idx[j]+1];after=v[idx[j]+1:np.searchsorted(t,min(t[-1],tc+.15,c[j+1] if j+1<len(c) else t[-1]),side='right')]
        peak=float(after.max()) if len(after) else float(v[idx[j]+1]);pre=float(before.min()) if len(before) else float(v[idx[j]])
        events.append({'cross_0_s':float(tc),'upstroke_time_s':float(tm),'max_sampled_dVdt_mV_ms':float(dv[i]),'gap_contribution_mV_ms':gap,'stim_contribution_mV_ms':stim,'intrinsic_residual_mV_ms':intrinsic,'INa_at_upstroke_nA':float(z[iname(k)][i]),'ICaL_at_upstroke_nA':float(z[calname(k)][i]),'peak_mV':peak,'pre_min_mV':pre,'amplitude_mV':peak-pre})
    return {'cross_0_s':c.tolist(),'cross_minus20_s':c20.tolist(),'count':len(c),'Vm_range_mV':[float(v.min()),float(v.max())],'calcium_ranges_mM':calcium,'positive_sampled_calcium':all(q[0]>0 for q in calcium.values()),'events':events}

def windows(r,stim,n):
    rows=[]
    for j in range(n):
        a=stim+j*BCL;b=a+BCL
        ev={k:[x for x in r[k]['events'] if a<=x['cross_0_s']<b] for k in K}
        one=all(len(ev[k])==1 for k in K)
        order=one and ev['AN'][0]['cross_0_s']<ev['N'][0]['cross_0_s']<ev['NH'][0]['cross_0_s']
        uporder=one and ev['AN'][0]['upstroke_time_s']<ev['N'][0]['upstroke_time_s']<ev['NH'][0]['upstroke_time_s']
        rows.append({'stim_s':a,'counts':{k:len(ev[k]) for k in K},'one_each_forward_0mV':bool(order),'one_each_forward_upstroke':bool(uporder),'AN_N_ms':1000*(ev['N'][0]['cross_0_s']-ev['AN'][0]['cross_0_s']) if order else None,'N_NH_ms':1000*(ev['NH'][0]['cross_0_s']-ev['N'][0]['cross_0_s']) if order else None})
    return rows

def compare(z,q,r,rr):
    assert len(z[T])==len(q[T]) and np.allclose(z[T],q[T],rtol=0,atol=1e-8)
    errs={k:float(np.max(np.abs(z[vname(k)]-q[vname(k)]))) for k in K}
    counts=all(r[k]['count']==rr[k]['count'] for k in K)
    timing={k:float(np.max(np.abs(np.array(r[k]['cross_0_s'])-rr[k]['cross_0_s']))*1000) if r[k]['count']==rr[k]['count'] and r[k]['count'] else None for k in K}
    return {'max_abs_Vm_mV':errs,'matching_0mV_counts':counts,'max_cross_error_ms':timing,'screen_0p1mV':bool(counts and max(errs.values())<=.1)}

def run(args):
    code,changes=load(args.root)
    import myokit
    m=myokit.parse_model(code);m.validate();states=[v.qname() for v in m.states()];assert len(states)==87 and m.time().qname()==T
    for k in K:
        assert abs(float(m.get(k+'_membrane.C').eval())*1e6-C[k])<1e-8
    for n in SIGNALS:m.get(n)
    protocol(myokit)
    print('Parent hashes, 87 states, capacitances, signals and pulse protocol verified.',flush=True)
    if args.check_only:return
    out=args.root/'checkpoint_4_3b_results';out.mkdir(exist_ok=True)
    model=out/'AN_N_NH_asymmetric.mmt';model.write_text(code,encoding='utf-8')
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    report={'status':'REVIEW_PENDING','parent_summary_sha256':PARENT,'parent_model_sha256':MODEL,'candidate_sha256':sha(model.read_bytes()),'script_sha256':sha(Path(__file__).read_bytes()),'myokit':myokit.__version__,'state_order':states,'changes':changes,'design':{'couplings_nS':CASES,'adapt_s':ADAPT,'free_s':FREE,'paced_s':PACED,'pause_s':PAUSE,'restart_s':RESTART,'pulse':{'amplitude_nA':AMP,'width_s':WIDTH,'offset_s':OFFSET,'bcl_s':BCL,'initial_count':20,'restart_count':8},'sample_interval_s':DT,'solvers':SOLVERS,'limitations':['All coupling values exploratory; no tissue distances.','Refined branch begins at same standard-adapted state and time, not independently adapted.','No state or time resets during free, pace, pause, restart.','Crossing and maximum slope are descriptive, not proof of regenerative propagation.','Intrinsic upstroke residual uses finite difference and edge current average; inaccurate if interval straddles a stimulus edge.','No escape in 20 s is not proof of permanent suppression.','Native fixed Na and K, unresolved volume/flux annotations.']},'cases':{}}
    fig,ax=plt.subplots(len(CASES),3,figsize=(14,2.0*len(CASES)),layout='constrained')
    for row,g in enumerate(CASES):
        key=f'{g[0]:g}_{g[1]:g}';print('g_in, g_out (nS):',g,flush=True)
        a=sim(myokit,m,g,'standard');a.run(ADAPT,log=myokit.LOG_NONE);st=list(a.state());b=sim(myokit,m,g,'refined');b.set_state(st);b.set_time(a.time());result={'state_at_50s':st}
        for label,span,col in [('free',FREE,None),('paced',PACED,0),('pause',PAUSE,1),('restart',RESTART,2)]:
            start=a.time();sa=list(a.state());sb=list(b.state());z=observe(a,span);q=observe(b,span);r={k:cell_metrics(z,k) for k in K};rr={k:cell_metrics(q,k) for k in K}
            r['solver']=compare(z,q,r,rr);r['start_s']=start;r['end_s']=a.time();r['start_state']=sa;r['end_state']=list(a.state());r['refined_start_state']=sb;r['refined_end_state']=list(b.state());r['phase_state_delta']={k:float(y-x) for k,x,y in zip(states,sa,a.state())};r['max_gap_sum_nA']=float(np.max(np.abs(sum(z[gapname(k)] for k in K))))
            if label in ('paced','restart'):
                n=20 if label=='paced' else 8;r['windows']=windows(r,start+OFFSET,n);r['forward_0mV_count']=sum(w['one_each_forward_0mV'] for w in r['windows']);r['forward_upstroke_count']=sum(w['one_each_forward_upstroke'] for w in r['windows']);r['refined_windows']=windows(rr,start+OFFSET,n)
            if col is not None:
                t=z[T]-start;mask=t>=span-3.3 if label!='pause' else np.ones(len(t),bool)
                for k,c in zip(K,['#d09142','#32998b','#8073b3']):ax[row,col].plot(t[mask],z[vname(k)][mask],lw=.8,color=c,label=k)
                ax[row,col].set(title=f'{key} nS | {label}',xlabel='Phase time (s)',ylabel='Vm (mV)');ax[row,col].grid(alpha=.2)
                if row==0:ax[row,col].legend(ncol=3,fontsize=7)
            # Keep full standard recordings locally; refined traces summarized, not archived.
            np.savez_compressed(out/f'{key}_{label}.npz',**z);result[label]=r
        report['cases'][key]=result
        (out/'avn_4_3b_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    fig.savefig(out/'avn_4_3b_traces.png',dpi=115);plt.close(fig)
    files=[out/'avn_4_3b_summary.json',out/'avn_4_3b_traces.png',model,Path(__file__)]
    with zipfile.ZipFile(args.root/'checkpoint_4_3b_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in files:z.write(p,p.name)
        z.writestr('manifest.json',json.dumps({p.name:sha(p.read_bytes()) for p in files},indent=2))
    print('Send checkpoint_4_3b_review.zip; keep NPZ files locally.',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--check-only',action='store_true');run(p.parse_args())
