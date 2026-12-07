#!/usr/bin/env python
"""Independent Myokit fixed-state audit of the PH-01a candidate.
No integration or drug-outcome validation is claimed. Writes JSON and a review ZIP.
"""
import argparse, hashlib, json, math, sys, zipfile, time, traceback
from pathlib import Path
R=Path(__file__).resolve().parent
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
def load(p): return json.loads(p.read_text(encoding='utf-8'))
def dump(p,data): p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def require(b,msg):
    if not b: raise RuntimeError(msg)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--san-model',type=Path,help='Optional exact frozen SAN MMT; SHA checked')
    ap.add_argument('--atrial-model',type=Path,help='Optional exact frozen atrial MMT; SHA checked')
    args=ap.parse_args()
    started=time.perf_counter(); result={'version':'PH-01a','scope':'Independent fixed-state RHS comparison; not physiological or drug validation','cases':[],'skipped_regions':[],'errors':[]}
    try:
        import myokit
        import numpy as np
        result['myokit_version']=myokit.__version__;result['python_version']=sys.version
        manifest=load(R/'sha256_manifest.json'); require(all(sha(R/k)==v for k,v in manifest.items()),'Package integrity mismatch')
        reg=load(R/'intervention_registry.json');fixtures=load(R/'myokit_fixtures.json')
        result['registry_sha256']=sha(R/'intervention_registry.json');result['fixtures_sha256']=sha(R/'myokit_fixtures.json')
        result['manifest_verified_files']=len(manifest)
        san=load(R/'models/SAN_META.json');atr=load(R/'models/ATRIAL_META.json');av=load(R/'models/AVN_META.json')
        pv=load(R/'models/native_PVJ.json');pnames=load(R/'models/native_rate_seeds.json')['state_names']
        vnames=[n.removeprefix('v0_') for n in pv['state_names'][368:413]]
        models={'AVN':(R/'models/AN_3N_NH.mmt',av['model_sha256'],av['state_order']),
          'Purkinje':(R/'models/trovato-2020.mmt',reg['provenance']['models/trovato-2020.mmt'],pnames),
          'Ventricle':(R/'models/ventricular_pacing_adapted_model.txt',reg['provenance']['models/ventricular_pacing_adapted_model.txt'],vnames)}
        for region,path,meta in [('SAN',args.san_model,san),('Atrium',args.atrial_model,atr)]:
            if path is None: result['skipped_regions'].append({'region':region,'reason':'Independent original MMT not bundled; generated RC6 RHS was audited separately in Node.'})
            else: models[region]=(path,meta['source_sha256'],meta['states'])
        # Do not silently substitute a different model or state order.
        original={}
        for region,(p,expected,names) in models.items():
            require(sha(p)==expected,'Wrong source bytes for '+region)
            m=myokit.parse_model(p.read_text(encoding='utf-8-sig').split('[[protocol]]')[0].split('[[script]]')[0]);m.validate()
            require([v.qname() for v in m.states()]==names,'State order differs for '+region)
            if region=='AVN':
                for name in ['network.g_edge','network.g_mid']:
                    v=m.get(name);v.set_rhs(myokit.Number(.002,v.unit()))
            elif region in ('SAN','Atrium'):
                meta=san if region=='SAN' else atr
                for name,value in zip(meta['inputs'],meta['defaults']):
                    v=m.get(name);v.set_rhs(myokit.Number(value,v.unit()))
            original[region]=m
        for i,f in enumerate(fixtures['fixtures']):
            region=f['region']
            if region not in original: continue
            try:
                m=original[region].clone();changed={}
                for target,factor in zip(fixtures['targets'],f['factors']):
                    if factor==1: continue
                    target_info=reg['regions'][region][target]
                    require(target_info['availability'] in ('active','partial'),'Inactive target in independent fixture')
                    if region=='AVN': names=[cell+'_'+target_info['parameter'].split('/')[-1][3:] for cell in ['AN','N1','N2','N3','NH']]
                    else:names=[target_info['parameter']]
                    # Explicit AVN name construction: strip the NH_ prefix from the registry abbreviation.
                    for name in names:
                        v=m.get(name);base=v.rhs();v.set_rhs(myokit.Multiply(base,myokit.Number(factor)));changed[name]=factor
                y=np.asarray(f['state'],dtype=float);ref=np.asarray(f['derivative'],dtype=float)
                require(y.shape==ref.shape==(m.count_states(),),'State or derivative size mismatch')
                d=np.asarray(m.evaluate_derivatives(y.tolist(),inputs={'time':0,'pace':0},ignore_errors=True),dtype=float)
                require(np.isfinite(d).all() and np.isfinite(ref).all(),'Nonfinite derivative')
                delta=np.abs(d-ref);tol=1e-8+1e-8*np.maximum(np.abs(d),np.abs(ref));scaled=delta/tol
                j=int(np.argmax(scaled));ok=bool(np.all(delta<=tol));row={'index':i,'region':region,'factors':f['factors'],'modified_parameters':changed,'max_abs_error':float(delta.max()),'max_tolerance_ratio':float(scaled.max()),'worst_state':list(m.states())[j].qname(),'pass':ok}
            except Exception as e: row={'index':i,'region':region,'factors':f['factors'],'pass':False,'error':str(e)}
            result['cases'].append(row); print(region,i,'PASS' if row['pass'] else 'FAIL',row.get('max_abs_error',row.get('error')),flush=True)
    except Exception as e: result['errors'].append({'error':str(e),'traceback':traceback.format_exc()})
    result['passed']=sum(c['pass'] for c in result['cases']);result['total']=len(result['cases']);result['pass_available_regions']=not result['errors'] and result['total']>0 and result['passed']==result['total'];result['all_five_regions_independent_pass']=result['pass_available_regions'] and not result['skipped_regions'];result['runtime_s']=time.perf_counter()-started
    p=R/'PH01a_myokit_validation.json';dump(p,result)
    with zipfile.ZipFile(R/'PH01a_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for n in ['PH01a_myokit_validation.json','PH01a_audit.json','plan_audit.json','baseline_replay.json','intervention_registry.json','myokit_fixtures.json','run_ph01_validation.py','sha256_manifest.json']:z.write(R/n,n)
    print(f"\nIndependent audit: {result['passed']}/{result['total']}; missing regions: {len(result['skipped_regions'])}.\nUpload PH01a_review.zip.")
    return 0 if result['pass_available_regions'] else 1
if __name__=='__main__': raise SystemExit(main())
