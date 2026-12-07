"""Offline audit; no model execution or modification."""
import argparse, csv, hashlib, json, statistics as st, zipfile
from pathlib import Path

def main():
 p=argparse.ArgumentParser(); p.add_argument('--root',type=Path,default=Path('.')); a=p.parse_args(); root=a.root
 with zipfile.ZipFile(root/'checkpoint_4_7a_review.zip') as z:
  manifest=json.loads(z.read('manifest.json'))
  for n,d in manifest.items():
   if hashlib.sha256(z.read(n)).hexdigest()!=d: raise ValueError('Hash mismatch: '+n)
  raw=z.read('avn_4_7a_summary.json'); x=json.loads(raw)
  assert hashlib.sha256(z.read('run_checkpoint_4_7a_v2.py')).hexdigest()==x['script_sha256']
 rows=[]; checks={}; cells=list(x['native_constants'])
 for key,c in x['cases'].items():
  checks[key]={'numerics':all(c[k] for k in ('matching_window_classifications','baseline_matches_CP4_5','positive_sampled_calcium')) and c['solver']['screen_0p1mV'], 'state_continuity':all(c[a][u]['end_state']==c[a][v]['start_state'] and c[a][u]['end_s']==c[a][v]['start_s'] for a in ('state_audit','refined_state_audit') for u,v in [('baseline','ACh'),('ACh','washout')])}
  for phase,d in c['phases'].items():
   tail=d['windows'][-8:]; clean=[w for w in tail if w['forward_0mV'] and w['forward_upstroke'] and all(w['counts'][k]==1 for k in cells) and w['AN_NH_delay_ms'] is not None]
   delays=[w['AN_NH_delay_ms'] for w in clean]; base=c['phases']['baseline']['tail_signals']
   for k in cells:
    s=d['tail_signals'][k]; ev=[e for w in tail for e in w['events'][k]]
    rows.append(dict(case=key,BCL_ms=c['BCL_ms'],ACh_uM=c['ACh_uM'],phase=phase,cell=k,crossings=sum(w['counts'][k] for w in tail),forward_clean=len(clean),median_delay_ms=st.median(delays) if delays else None,pre_Vm_mV=st.median(s['pre_stim_Vm_mV']),delta_pre_Vm_mV=st.median(s['pre_stim_Vm_mV'])-st.median(base[k]['pre_stim_Vm_mV']),IKACh_min_nA=s['IKACh_range_nA'][0],IKACh_max_nA=s['IKACh_range_nA'][1],Cai_min_nM=s['Cai_range_nM'][0],Cai_max_nM=s['Cai_range_nM'][1],median_upstroke=st.median([e['max_sampled_dVdt_mV_ms'] for e in ev]) if ev else None,median_ICaL_upstroke_nA=st.median([e['ICaL_at_upstroke_nA'] for e in ev]) if ev else None))
  b,e,w=[c['phases'][p]['tail_summary'] for p in ('baseline','ACh','washout')]
  checks[key].update(exposure_counts=e['counts'],washout_counts_match=w['counts']==b['counts'],first_missing_crossing_cell=next((k for k in cells if e['counts'][k]==0),None))
 out=root/'checkpoint_4_7a_audit';out.mkdir(exist_ok=True)
 with (out/'cell_phase_metrics.csv').open('w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
 (out/'audit.json').write_text(json.dumps({'status':'PHYSIOLOGICAL_REVIEW_REQUIRED','source_sha256':hashlib.sha256(raw).hexdigest(),'checks':checks,'limitations':['Crossings are not definitive action potential classifications.','Finite washout, no equilibrium claim.','Pre-stimulus voltage is not necessarily resting potential.']},indent=2))
 for k,v in checks.items():print(k,v)
if __name__=='__main__':main()
