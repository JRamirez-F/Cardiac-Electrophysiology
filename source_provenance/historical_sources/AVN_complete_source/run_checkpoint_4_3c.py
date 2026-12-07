"""CP4.3c: nodal-core size and electrotonic loading (exploratory).
Run beside run_checkpoint_4_3b.py in cardiac_checkpoint_4_1.
Native rabbit ionic equations unchanged. Time s, current nA, voltage mV.
"""
import argparse, hashlib, json, re, zipfile
from pathlib import Path
import numpy as np
import run_checkpoint_4_3b as prev
PARENT='f9f203ffac534c9ff0b2e8b4214ca37539f3dfe5db0fcf23f270451a1109515b'
HELPER='c8e3a079ee960a5a0e523ea1a6142a8588f5a6d818959501fd281fcee09c87ae'
CASES=[(1,2),(2,2),(3,2),(5,2),(8,2),(3,5),(5,5),(8,5)]
EDGE=2.; PHASES=[('free',prev.FREE),('paced',prev.PACED),('pause',prev.PAUSE),('restart',prev.RESTART)]
T=prev.T

def sha(b):return hashlib.sha256(b).hexdigest()
def read_parent(root):
    assert sha(Path(prev.__file__).read_bytes())==HELPER,'4.3b helper hash mismatch'
    for p in (root/'checkpoint_4_3b_results'/'avn_4_3b_summary.json',root/'avn_4_3b_summary.json'):
        if p.is_file():raw=p.read_bytes();break
    else:
        with zipfile.ZipFile(root/'checkpoint_4_3b_review.zip') as z:raw=z.read('avn_4_3b_summary.json')
    assert sha(raw)==PARENT,'4.3b summary hash mismatch'
    d=json.loads(raw);code,_=prev.load(root)
    assert d['candidate_sha256'] in (sha(code.encode()),sha(code.replace('\n','\r\n').encode())),'4.3b candidate reconstruction mismatch'
    assert d['script_sha256']==HELPER
    return d,code

def build(code,n):
    # Clone entire N-cell component set, changing names and only the junctional-current reference.
    a=code.index('[network]'); hdr=code[:a]; parts=re.split(r'(?m)(?=^\[[A-Za-z_]\w*\]\s*$)',code[a:]);
    body={k:''.join(p for p in parts if p.startswith('['+k+'_')) for k in ('AN','N','NH')}
    assert all(body.values())
    init={k:[l for l in hdr.splitlines() if l.startswith(k+'_')] for k in body}
    assert all(len(v)==29 for v in init.values())
    cells=['AN']+[f'N{i}' for i in range(1,n+1)]+['NH']
    def rename(s,k):
        if k in ('AN','NH'):return s
        return re.sub(r'\bN_',k+'_',s).replace('network.i_N / C','network.i_'+k+' / C')
    initial=[];bodies=[]
    for k in cells:
        src=k if k in ('AN','NH') else 'N'
        initial += [rename(x,k) for x in init[src]]
        bodies.append(rename(body[src],k))
    net=['[network]','time = 0 [s] bind time','    in [s]','pace = 0 bind pace','    in [1]','g_edge = 0 [uS]','    in [uS]','g_mid = 0 [uS]','    in [uS]']
    for i,k in enumerate(cells):
        terms=[]
        for j in (i-1,i+1):
            if 0<=j<len(cells):
                g='g_edge' if min(i,j)==0 or max(i,j)==len(cells)-1 else 'g_mid'
                terms.append(f'network.{g} * ({k}_membrane.V - {cells[j]}_membrane.V)')
        net += [f'i_{k} = '+' + '.join(terms),'    in [nA]']
    text='[[model]]\nname: CP43c_'+str(n)+'_N_cells\n'+'\n'.join(initial)+'\n\n'+'\n'.join(net)+'\n\n'+'\n'.join(bodies)
    assert len(re.findall(r'(?m)^dot\(V\)',text))==len(cells)
    assert 'network.g_in' not in text and 'network.g_out' not in text
    assert 'network.i_N / C' not in text
    return text,cells,[x.split(' = ',1)[0] for x in initial]

def configure_helpers(cells):
    prev.K=tuple(cells);prev.C={k:40. if k in ('AN','NH') else 29. for k in cells}
    prev.SIGNALS=[T,'network.pace']+[prev.vname(k) for k in cells]+[prev.gapname(k) for k in cells]+[prev.iname(k) for k in cells]+[prev.calname(k) for k in cells]+[prev.caname(k,x) for k in cells for x in prev.CA]

def make_sim(myokit,m,g,mode):
    s=myokit.Simulation(m,prev.protocol(myokit));a,r,h=prev.SOLVERS[mode];s.set_tolerance(abs_tol=a,rel_tol=r);s.set_max_step_size(h);s.set_constant('network.g_edge',EDGE/1000);s.set_constant('network.g_mid',g/1000);return s

def windows(r,cells,stim,n):
    rows=[]
    for j in range(n):
        a=stim+j*prev.BCL;b=a+prev.BCL
        ev={k:[x for x in r[k]['events'] if a<=x['cross_0_s']<b] for k in cells}
        one=all(len(ev[k])==1 for k in cells)
        tc=[ev[k][0]['cross_0_s'] for k in cells] if one else []
        tu=[ev[k][0]['upstroke_time_s'] for k in cells] if one else []
        forward=one and all(x<y for x,y in zip(tc,tc[1:]));up=one and all(x<y for x,y in zip(tu,tu[1:]))
        rows.append({'stim_s':a,'counts':{k:len(ev[k]) for k in cells},'forward_0mV':bool(forward),'forward_upstroke':bool(up),'cross_times_s':tc,'upstroke_times_s':tu,'AN_NH_delay_ms':1000*(tc[-1]-tc[0]) if forward else None})
    return rows

def escape(r,cells,start):
    return {k:{'count':r[k]['count'],'first_latency_ms':1000*(r[k]['cross_0_s'][0]-start) if r[k]['count'] else None,'rate_bpm':60/float(np.mean(np.diff(r[k]['cross_0_s']))) if r[k]['count']>1 else None} for k in cells}

def run(args):
    root=args.root;parent,code=read_parent(root)
    import myokit
    models={}
    for n in sorted(set(n for n,g in CASES)):
        text,cells,states=build(code,n);configure_helpers(cells);m=myokit.parse_model(text);m.validate();assert [v.qname() for v in m.states()]==states;assert m.time().qname()==T
        for k in cells:assert abs(float(m.get(k+'_membrane.C').eval())*1e6-prev.C[k])<1e-8
        for v in prev.SIGNALS:m.get(v)
        models[n]=(text,cells,states,m)
    prev.protocol(myokit)
    print('Parent and helper hashes, all five topologies, state orders, capacitances and signals verified.',flush=True)
    if args.check_only:return
    out=root/'checkpoint_4_3c_results';out.mkdir(exist_ok=True)
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    report={'status':'REVIEW_PENDING','parent_summary_sha256':PARENT,'parent_candidate_sha256':parent['candidate_sha256'],'helper_sha256':HELPER,'script_sha256':sha(Path(__file__).read_bytes()),'myokit':myokit.__version__,'design':{'cases_N_count_internal_nS':CASES,'edge_nS':EDGE,'adapt_s':prev.ADAPT,'phases_s':PHASES,'pulse':parent['design']['pulse'],'solvers':prev.SOLVERS,'sample_interval_s':prev.DT,'limitations':['Exploratory one-dimensional rabbit network; no distances or dual pathways. No fitted human parameters.','All copies of N start in the same 4.3a isolated reference state; 50 s adaptation from that configuration, not proof of unique attractor.','Refined branch begins at standard-adapted state; both branches continuous thereafter.','Crossing and slope order are descriptive; no artificial conduction triggers.','No escape in 20 s does not prove permanent suppression.','Native fixed Na and K, unresolved volume/flux annotations.']},'models':{},'cases':{}}
    for n,(text,cells,states,m) in models.items():
        p=out/f'AN_{n}N_NH.mmt';p.write_text(text,encoding='utf-8');report['models'][str(n)]={'sha256':sha(p.read_bytes()),'state_order':states,'cells':cells}
    fig,ax=plt.subplots(len(CASES),3,figsize=(14,2.1*len(CASES)),layout='constrained')
    for row,(n,g) in enumerate(CASES):
        key=f'{n}N_{g:g}nS';text,cells,states,m=models[n];configure_helpers(cells);print(key,flush=True)
        a=make_sim(myokit,m,g,'standard');a.run(prev.ADAPT,log=myokit.LOG_NONE);st=list(a.state());b=make_sim(myokit,m,g,'refined');b.set_state(st);b.set_time(a.time());result={'state_at_50s':st}
        for label,span in PHASES:
            start=a.time();sa=list(a.state());sb=list(b.state());z=prev.observe(a,span);q=prev.observe(b,span);r={k:prev.cell_metrics(z,k) for k in cells};rr={k:prev.cell_metrics(q,k) for k in cells}
            r['solver']=prev.compare(z,q,r,rr);r.update(start_s=start,end_s=a.time(),start_state=sa,end_state=list(a.state()),refined_start_state=sb,refined_end_state=list(b.state()),max_gap_sum_nA=float(np.max(np.abs(sum(z[prev.gapname(k)] for k in cells)))))
            if label in ('paced','restart'):
                count=20 if label=='paced' else 8;r['windows']=windows(r,cells,start+prev.OFFSET,count);r['refined_windows']=windows(rr,cells,start+prev.OFFSET,count);r['forward_0mV_count']=sum(w['forward_0mV'] for w in r['windows']);r['forward_upstroke_count']=sum(w['forward_upstroke'] for w in r['windows'])
            else:r['escape']=escape(r,cells,start);r['refined_escape']=escape(rr,cells,start)
            if label!='free':
                col={'paced':0,'pause':1,'restart':2}[label];t=z[T]-start;mask=t>=span-3.3 if label!='pause' else np.ones(len(t),bool)
                for i,k in enumerate(cells):ax[row,col].plot(t[mask],z[prev.vname(k)][mask],lw=.7,color=('#d09142' if k=='AN' else '#8073b3' if k=='NH' else plt.cm.viridis(.2+.6*(i-1)/max(1,n-1))),label=k)
                ax[row,col].set(title=f'{key} | {label}',xlabel='Phase time (s)',ylabel='Vm (mV)');ax[row,col].grid(alpha=.2)
                if row==0:ax[row,col].legend(ncol=3,fontsize=7)
            # Keep full standard data locally, not in the review ZIP.
            np.savez_compressed(out/f'{key}_{label}.npz',**z)
            result[label]=r;del z,q,rr
        report['cases'][key]=result;(out/'avn_4_3c_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    fig.savefig(out/'avn_4_3c_traces.png',dpi=130);plt.close(fig)
    files=[out/'avn_4_3c_summary.json',out/'avn_4_3c_traces.png',*sorted(out.glob('AN_*N_NH.mmt')),Path(__file__)]
    with zipfile.ZipFile(root/'checkpoint_4_3c_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in files:z.write(p,p.name)
        z.writestr('manifest.json',json.dumps({p.name:sha(p.read_bytes()) for p in files},indent=2))
    print('Send checkpoint_4_3c_review.zip (raw NPZ stay local).')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--check-only',action='store_true');run(p.parse_args())
