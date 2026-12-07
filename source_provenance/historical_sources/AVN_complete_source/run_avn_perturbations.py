"""CP4.7b / 4.8: reversible targeted conductance perturbations, not drug or receptor models."""
import argparse, csv, hashlib, json, statistics, zipfile
from pathlib import Path
import numpy as np
import run_checkpoint_4_7a_v2 as base
p4,p5,h=base.p4,base.p5,base.h

def digest(b):return hashlib.sha256(b).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--checkpoint',choices=['4.7b','4.8'],default='4.7b');p.add_argument('--check-only',action='store_true');p.add_argument('--gcal-suffix',help='Exact native constant suffix after cell prefix, e.g. L_type_calcium_current.<name>');p.add_argument('--bcl',type=int,nargs='+');a=p.parse_args()
 import myokit
 raw,meta,st,parent=base.load(a.root);cells=meta['cells'];p4.configure(cells)
 m=myokit.parse_model(raw.decode());m.validate();assert [v.qname() for v in m.states()]==meta['state_order']
 candidates=[]
 for v in m.variables(deep=True):
  q=v.qname()
  if q.startswith(cells[0]+'_L_type_calcium_current.') and v.is_literal() and not v.is_state():candidates.append(q[len(cells[0])+1:])
 print('Native literal ICaL component constants:',flush=True)
 for suffix in candidates:
  print(suffix,[(k,float(m.get(k+'_'+suffix).eval())) for k in cells],flush=True)
 print('Native ICaL equations:')
 for k in cells:
  for v in m.get(k+'_L_type_calcium_current').variables():print(v.qname(),v.rhs())
 if not a.gcal_suffix:
  print('No conductance selected; inspect equations and pass --gcal-suffix EXACT_SUFFIX. No simulations run.');return
 assert a.gcal_suffix in candidates,'Select a verified native literal constant'
 names={k:k+'_'+a.gcal_suffix for k in cells}; original={k:float(m.get(q).eval()) for k,q in names.items()}
 assert all(m.get(q).is_literal() and original[k]>0 for k,q in names.items())
 rates=a.bcl or ([825,225,175] if a.checkpoint=='4.7b' else [825,325,225]); factors=[1.,1.5,2.] if a.checkpoint=='4.7b' else [1.,.75,.5,.25]
 for ms in rates:
  base.validate_schedule(ms);assert str(ms) in parent['cases'],'Missing exact CP4.5 rate control'
 for q in h.SIGNALS:m.get(q)
 if a.check_only:return
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 out=a.root/('checkpoint_'+a.checkpoint.replace('.','_')+'_results');out.mkdir(exist_ok=True)
 report={'status':'REVIEW_PENDING','checkpoint':a.checkpoint,'model_sha256':meta['sha256'],'parent_summary_sha256':base.PARENT,'script_sha256':digest(Path(__file__).read_bytes()),'myokit':myokit.__version__,'state_order':meta['state_order'],'initial_state':st,'native_constants':original,'constant_qnames':names,'design':{'rates_ms':rates,'factors':factors,'phases':base.PHASES,'tail_beats':base.TAIL,'switch_lead_ms':base.SWITCH_LEAD_MS,'solver_settings':h.SOLVERS,'coupling_nS':p4.G,'stimulus_nA':p4.AMP,'stimulus_width_s':p4.WIDTH,'sample_interval_s':h.DT,'scope':'Uniform reversible ICaL conductance scaling; no beta receptor kinetics or drug concentration interpretation.'},'cases':{}}
 rows=[]
 def simulate(s,ms,factor):
  p4.reset(s,st,base.protocol(myokit,ms));chunks=[];audit={}
  for k,q in names.items():s.set_constant(q,original[k]);s.set_constant(base.name(k,'ACh'),0.)
  for i,(phase,starts,end) in enumerate(base.schedule(ms)):
   t0=s.time();state=list(s.state());stop=base.phase_stop(ms,i);f=factor if i==1 else 1.
   for k,q in names.items():s.set_constant(q,original[k]*f)
   assert list(s.state())==state and s.time()==t0
   z=h.observe(s,stop-t0);first,last=round(t0/h.DT),round(stop/h.DT);ticks=np.rint(z[h.T]/h.DT).astype(np.int64);keep=(ticks>=first)&(ticks<last)
   assert np.all(np.abs(z[h.T]-ticks*h.DT)<1e-8) and np.array_equal(ticks[keep],np.arange(first,last,dtype=np.int64))
   chunks.append({k:v[keep] for k,v in z.items()});audit[phase]={'start_s':t0,'end_s':s.time(),'start_state':state,'end_state':list(s.state()),'factor':f};assert abs(s.time()-stop)<1e-10
   print(ms,factor,phase,flush=True)
  for u,v in [('baseline','ACh'),('ACh','washout')]:assert audit[u]['end_state']==audit[v]['start_state']
  z={k:np.concatenate([c[k] for c in chunks]) for k in h.SIGNALS};r=p4.summary_of(z,cells);ph={}
  for phase,starts,end in base.schedule(ms):
   w=p5.windows(r,cells,starts,ms/1000);tail=w[-base.TAIL:];ph[phase]={'windows':w,'tail_summary':p5.summarize(tail,cells)}
  return z,r,ph,audit
 sims=[p4.sim(myokit,m,base.protocol(myokit,rates[0]),s) for s in ('standard','refined')]
 fig,axs=plt.subplots(len(rates)*len(factors),3,figsize=(14,2.4*len(rates)*len(factors)),squeeze=False,layout='constrained')
 for row,(ms,factor) in enumerate((ms,f) for ms in rates for f in factors):
  key=f'{ms}ms_{factor:g}x';z,r,ph,au=simulate(sims[0],ms,factor);q,rr,ref,ar=simulate(sims[1],ms,factor)
  report['cases'][key]={'phases':ph,'refined_phases':ref,'state_audit':au,'refined_state_audit':ar,'solver':p4.compare(z,q,r,rr),'matching_window_classifications':all(p5.matching(ph[k]['windows'],ref[k]['windows']) for k,_ in base.PHASES),'baseline_matches_CP4_5':p5.matching(parent['cases'][str(ms)]['train'],ph['baseline']['windows']),'positive_sampled_calcium':p4.positive(r) and p4.positive(rr),'max_gap_sum_nA':max(p4.gap(z,cells),p4.gap(q,cells))}
  np.savez_compressed(out/(key+'.npz'),**z)
  for j,(phase,starts,end) in enumerate(base.schedule(ms)):
   s=ph[phase]['tail_summary'];w=ph[phase]['windows'][-base.TAIL:];delays=[v['AN_NH_delay_ms'] for v in w if v['forward_0mV'] and v['forward_upstroke'] and all(v['counts'][k]==1 for k in cells) and v['AN_NH_delay_ms'] is not None];rows.append({'case':key,'phase':('exposure' if phase=='ACh' else phase),**s['counts'],'forward_both':s['forward_both'],'median_clean_delay_ms':statistics.median(delays) if delays else None,'NH_pattern':str(s['NH_pattern'])})
   t=z[h.T];lo=starts[-4];mask=(t>=lo)&(t<base.phase_stop(ms,j));ax=axs[row,j]
   for k in cells:ax.plot((t[mask]-lo)*1000,z[h.vname(k)][mask],lw=.8,label=k)
   ax.set(title=key+' '+('exposure' if phase=='ACh' else phase),xlabel='ms',ylabel='mV');ax.grid(alpha=.2)
   if row==j==0:ax.legend(ncol=5,fontsize=7)
  (out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False))
 fig.savefig(out/'traces.png',dpi=115);plt.close(fig)
 with (out/'metrics.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 files=[out/n for n in ('summary.json','metrics.csv','traces.png')]+[Path(__file__),Path(base.__file__)]
 with zipfile.ZipFile(a.root/('checkpoint_'+a.checkpoint.replace('.','_')+'_review.zip'),'w',zipfile.ZIP_DEFLATED) as z:
  for f in files:z.write(f,f.name)
  z.writestr('manifest.json',json.dumps({f.name:digest(f.read_bytes()) for f in files},indent=2))
 print('Review archive created; NPZ traces retained locally.')
if __name__=='__main__':main()
