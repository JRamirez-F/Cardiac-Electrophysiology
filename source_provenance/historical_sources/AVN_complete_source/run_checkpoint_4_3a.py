"""CP4.3a: exploratory symmetric AN--N--NH electrotonic loading.
Run in cardiac_checkpoint_4_1. No changes to native ionic coefficients.
"""
import argparse, hashlib, json, re, zipfile
from pathlib import Path
import numpy as np
HASHES={'AN':'1ce7f6524fe71e12e9b483c561c815a9a1336351f3d2688774367ab8840d248d','N':'e72f60c660a72e88c0a6d9a720b8fd9c2ef4134af10c973d5107f3c96f329811','NH':'f55ea652eb752f40ca30246d220cfca146c22d0ccdccd06a0b59148aae66cf65'}
PARENT='547353b54a12df657600a997fc87444b0e547ebf234dcddd62be7a8ca4678550'
G=[0,.05,.1,.25,.5,1,2,5,10,20] # nS, exploratory, not literature-fit
DT=.0001; BCL=.825; OFFSET=.1; WIDTH=.001; AMP=-2.
SOLVERS={'standard':(1e-9,1e-8,.001),'refined':(1e-11,1e-10,.0001)}
T='network.time'; K=list(HASHES); CA=['Cai','Casub','Ca_up','Ca_rel']
def sha(b):return hashlib.sha256(b).hexdigest()
def read_parent(root):
    p=root/'checkpoint_4_2_results'/'avn_4_2_summary.json'
    if p.exists():b=p.read_bytes()
    else:
        with zipfile.ZipFile(root/'checkpoint_4_2_results_review.zip') as z:b=z.read('avn_4_2_summary.json')
    if sha(b)!=PARENT:raise RuntimeError('4.2 summary hash mismatch')
    return json.loads(b)
def build(root,d):
    initials=[]; bodies=[]; states={}; changes=[]
    for k,h in HASHES.items():
        p=root/'checkpoint_4_1_results'/'models'/f'{k}_native.mmt'
        b=p.read_bytes();assert sha(b)==h, f'Hash mismatch: {p}'
        text=b.decode().replace("\r\n","\n"); tail=text.split('# Initial values',1)[1]
        start=re.search(r'^\[[A-Za-z_][\w]*\]\s*$',tail,re.M).start()
        init,body=tail[:start],tail[start:]
        comps=re.findall(r'^\[([A-Za-z_]\w*)\]\s*$',body,re.M)
        mapping={x:k+'_'+x for x in comps}
        def prefix(s):
            s=re.sub(r'\b([A-Za-z_]\w*)\.(?=[A-Za-z_]\w*)',lambda m:mapping.get(m[1],m[1])+'.',s)
            return re.sub(r'^\[([A-Za-z_]\w*)\]',lambda m:'['+mapping[m[1]]+']',s,flags=re.M)
        # Exact ordered, adapted isolated startup states from 4.2.
        cond=d['conditions'][k+'_free']; names=cond['state_order']; values=cond['startup_state']; assert len(names)==len(values)==29
        states[k]=[prefix(n) for n in names]
        initials.extend(f'{n} = {float(v):.17g}' for n,v in zip(states[k],values))
        body=prefix(body)
        body,n=re.subn(r'^time = 0 \[s\] bind time$', 'time = network.time',body,flags=re.M);assert n==1
        # Native pacing disabled on NH; explicit signed input only to AN.
        if k!='N':
            body,n=re.subn(r'^i_Stim = .*$', 'i_Stim = network.pace * 1 [nA]' if k=='AN' else 'i_Stim = 0 [nA]',body,flags=re.M);assert n==1
        # Add outward-positive gap current to membrane equation.
        links={'AN':'network.g * (AN_membrane.V - N_membrane.V)', 'N':'network.g * (N_membrane.V - AN_membrane.V) + network.g * (N_membrane.V - NH_membrane.V)', 'NH':'network.g * (NH_membrane.V - N_membrane.V)'}
        def replace(m):
            old=m[0];new=old+' - network.i_'+k+' / C';changes.append({'cell':k,'old':old,'new':new});return new
        body,n=re.subn(r'^dot\(V\) = .*$',replace,body,flags=re.M);assert n==1
        bodies.append(body)
    net='[network]\ntime = 0 [s] bind time\n    in [s]\npace = 0 bind pace\n    in [1]\ng = 0 [uS]\n    in [uS]\n'+''.join(f'i_{k} = {links[k]}\n    in [nA]\n' for k in K)
    return '[[model]]\nname: CP43a_AN_N_NH\n'+'\n'.join(initials)+'\n\n'+net+'\n'+'\n'.join(bodies),states,changes

def cross(t,v):
    i=np.flatnonzero((v[:-1]<0)&(v[1:]>=0));return t[i]-v[i]*(t[i+1]-t[i])/(v[i+1]-v[i])
def metrics(z):
    t=z[T];r={};
    for k in K:
        v=z[k+'_membrane.V']; c=cross(t,v); ca={x:[float(z[k+'_intracellular_calcium_concentration.'+x].min()),float(z[k+'_intracellular_calcium_concentration.'+x].max())] for x in CA}
        r[k]={'cross_s':c.tolist(),'count':len(c),'rate_bpm':float(60/np.mean(np.diff(c))) if len(c)>1 else None,'Vm_range_mV':[float(v.min()),float(v.max())],'max_sampled_dVdt_mV_ms':float(np.max(np.diff(v)/np.diff(t))/1000),'calcium_ranges_mM':ca,'positive_sampled_calcium':all(x[0]>0 for x in ca.values())}
    r['max_gap_sum_nA']=float(np.max(np.abs(sum(z['network.i_'+k] for k in K))))
    return r

def pair(a,b):
    return {k:{'standard_count':len(a[k]['cross_s']),'refined_count':len(b[k]['cross_s']),'max_cross_error_ms':float(np.max(np.abs(np.array(a[k]['cross_s'])-b[k]['cross_s']))*1000) if len(a[k]['cross_s'])==len(b[k]['cross_s']) and a[k]['cross_s'] else None} for k in K}
def protocol(myokit,paced):
    p=myokit.Protocol()
    if paced:p.schedule(AMP,OFFSET,WIDTH,BCL,0)
    return p

def make_sim(myokit,m,g,paced,mode,state=None):
    s=myokit.Simulation(m,protocol(myokit,paced));a,r,h=SOLVERS[mode];s.set_tolerance(abs_tol=a,rel_tol=r);s.set_max_step_size(h);s.set_constant('network.g',g/1000)
    if state is not None:s.set_state(list(state))
    return s

def observe(s,span,signals):
    z=s.run(span,log=signals,log_interval=DT).npview();z={k:np.asarray(z[k],dtype=float) for k in signals}
    if not all(np.isfinite(v).all() for v in z.values()) or not np.isfinite(s.state()).all():raise RuntimeError('Nonfinite recording')
    return z

def sequence(r,start,stop):
    # Count events within each external stimulus window; no assumption that crossings prove capture.
    a=[]
    for stim in np.arange(OFFSET,stop,BCL):
        if stim<start or stim+BCL>stop+1e-9:continue
        ev={k:[t for t in r[k]['cross_s'] if stim<=t<stim+BCL] for k in K}
        ordered=all(len(ev[k])==1 for k in K) and ev['AN'][0]<ev['N'][0]<ev['NH'][0]
        a.append({'stim_s':float(stim),'events_s':ev,'one_each_forward_order':bool(ordered),'AN_to_N_ms':(ev['N'][0]-ev['AN'][0])*1000 if ordered else None,'N_to_NH_ms':(ev['NH'][0]-ev['N'][0])*1000 if ordered else None})
    return a

def run(args):
    root=args.root; d=read_parent(root);code,states,changes=build(root,d)
    import myokit
    m=myokit.parse_model(code);m.validate();assert len(list(m.states()))==87; assert m.time().qname()==T
    assert [v.qname() for v in m.states()]==sum(states.values(),[])
    print('Verified 3 native models, parent summary, 87-state network and state order.',flush=True)
    if args.check_only:return
    out=root/'checkpoint_4_3a_results';out.mkdir(exist_ok=True);(out/'AN_N_NH_candidate.mmt').write_text(code,encoding='utf-8')
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    signals=[T,'network.pace']+[k+'_membrane.V' for k in K]+['network.i_'+k for k in K]+[k+'_intracellular_calcium_concentration.'+x for k in K for x in CA]
    report={'status':'REVIEW_PENDING','parent_summary_sha256':PARENT,'native_model_hashes':HASHES,'script_sha256':sha(Path(__file__).read_bytes()),'candidate_sha256':sha((out/'AN_N_NH_candidate.mmt').read_bytes()),'solver_settings':SOLVERS,'design':{'conductance_nS':G,'topology':'AN--N--NH; reciprocal ohmic links, equal g on both edges','free_adaptation_s':20,'free_observation_s':5,'paced_observation_s':16.5,'pulse':{'amplitude_nA':AMP,'width_s':WIDTH,'offset_s':OFFSET,'bcl_s':BCL},'limitations':['Exploratory equal conductances, not calibrated tissue parameters.','No His or human atrium yet; 0 mV crossings are descriptive and not proof of propagation or regenerative capture.','Standard and refined branches start from same standard-adapted state; not independent long-term convergence.','Clock resets between free and paced branches but all 87 states retained; no resets within paced branch.','Na/K fixed in native models; calcium volume/flux annotations remain unresolved.']},'voltage_rhs_changes':changes,'cases':{}}
    fig,ax=plt.subplots(len(G),2,figsize=(12,2.1*len(G)),layout='constrained')
    for j,g in enumerate(G):
        print('g =',g,'nS',flush=True)
        s=make_sim(myokit,m,g,False,'standard');s.run(20,log=myokit.LOG_NONE);st=list(s.state())
        row={'adapted_state':st}
        for col,(label,paced,span) in enumerate([('free',False,5.),('paced',True,16.5)]):
            a=make_sim(myokit,m,g,paced,'standard',st);b=make_sim(myokit,m,g,paced,'refined',st)
            z=observe(a,span,signals);q=observe(b,span,signals);assert np.allclose(z[T],q[T],rtol=0,atol=1e-9)
            r=metrics(z); rr=metrics(q); comparisons=pair(r,rr)
            errors={k:float(np.max(np.abs(z[k+'_membrane.V']-q[k+'_membrane.V']))) for k in K}
            r['solver']={'voltage_max_abs_mV':errors,'events':comparisons,'screen_0p1mV':max(errors.values())<=.1 and all(x['standard_count']==x['refined_count'] for x in comparisons.values())}
            r['final_state']=list(a.state())
            if paced:r['stimulus_windows']=sequence(r,0,span)
            row[label]=r
            mask=z[T]>=span-3.3
            for k,c in zip(K,['#d09142','#32998b','#8073b3']):ax[j,col].plot(z[T][mask],z[k+'_membrane.V'][mask],lw=.8,label=k,color=c)
            ax[j,col].set(title=f'{g:g} nS | {label}',ylabel='Vm (mV)',xlabel='Time (s)');ax[j,col].grid(alpha=.2)
            if j==0:ax[j,col].legend(loc='upper right',ncol=3,fontsize=8)
            np.savez_compressed(out/f'g{g:g}_{label}.npz',**z)
        report['cases'][str(g)]=row
        (out/'avn_4_3a_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    fig.savefig(out/'avn_4_3a_traces.png',dpi=130);plt.close(fig)
    files=[out/'avn_4_3a_summary.json',out/'avn_4_3a_traces.png',out/'AN_N_NH_candidate.mmt',Path(__file__)]
    with zipfile.ZipFile(root/'checkpoint_4_3a_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in files:z.write(p,p.name)
        z.writestr('manifest.json',json.dumps({p.name:sha(p.read_bytes()) for p in files},indent=2))
    print('Send checkpoint_4_3a_review.zip (raw NPZ stay local).')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--check-only',action='store_true');run(p.parse_args())
