"""Build isolated PH-01a candidate; never modifies RC6 or published models."""
from pathlib import Path
import hashlib,json,re,subprocess,shutil
R=Path(__file__).resolve().parent
read=lambda n:(R/n).read_text()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def once(s,a,b):
 if s.count(a)!=1: raise ValueError(f'Expected unique match: {a} ({s.count(a)})')
 return s.replace(a,b,1)
targets=['INa','ICaL','IKr','IKs','INaL']
# Mapping is exact to the RC6 generated equations, with documented native targets.
regions={
'SAN':{'INa':('i_Na.g_Na','0.0223','active'),'ICaL':('i_CaL.P_CaL','0.5046812','active'),'IKr':('i_Kr.g_Kr','0.004989099 * sqrt(Ko/5.4)','active'),'IKs':('i_Ks.g_Ks_','0.000863714','active'),'INaL':('i_Na.g_Na_L','0','inactive')},
'Atrium':{'INa':('ina.gNa','23','active'),'ICaL':('ical.scale','1 * (1+0.5*beta_cal)','active'),'IKr':('ikr.gKr','0.035','active'),'IKs':('iks.gKs_base','0.0035','active'),'INaL':('inal.gNaL','0.0025 * mode.AF (AF=0)','inactive')},
'AVN':{'INa':('AN/N1/N2/N3/NH_fast_sodium_current.g_Na','[5e-7,0,0,0,5e-7]','partial'),'ICaL':('AN/N1/N2/N3/NH_L_type_calcium_current.g_CaL','[0.0185,0.009,0.009,0.009,0.021] * existing CaL drive','active'),'IKr':('AN/N1/N2/N3/NH_rapid_delayed_rectifier_potassium_current.g_Kr','[0.0015,0.0035,0.0035,0.0035,0.002]','active'),'IKs':(None,None,'absent'),'INaL':(None,None,'absent')},
'Purkinje':{'INa':('ina.gNa','39.4572','active'),'ICaL':('ical.PCa','0.000077677','active'),'IKr':('ikr.gKr','0.0342','active'),'IKs':('iks.gKs','0.0029','active'),'INaL':('inal.gNaL','0.0189','active')},
'Ventricle':{'INa':('INa.GNa','11.7802','active'),'ICaL':('ICaL.PCa_b','0.000083757','active'),'IKr':('IKr.GKr_b','0.0321','active'),'IKs':('IKs.GKs_b','0.0011','active'),'INaL':('INaL.GNaL_b','0.0279','active')}}
up=read('upstreamSource.js')
for region,entries in [('SAN',[('  const v243 = 0.0223; // i_Na.g_Na','0.0223',0),('  const v171 = 0.5046812; // i_CaL.P_CaL','0.5046812',1),('  const v214 = (0.004989099*Math.sqrt((u[2]/5.4))); // i_Kr.g_Kr','(0.004989099*Math.sqrt((u[2]/5.4)))',2),('  const v226 = 0.000863714; // i_Ks.g_Ks_','0.000863714',3)]),('Atrium',[('  const v156 = 23; // ina.gNa','23',0),('  const v101 = (1*(1+(0.5*v246))); // ical.scale','(1*(1+(0.5*v246)))',1),('  const v131 = 0.035; // ikr.gKr','0.035',2),('  const v140 = 0.0035; // iks.gKs_base','0.0035',3)])]:
 for line,expr,i in entries:up=once(up,line,line.replace('= '+expr+';',f'= ({expr})*PH.{region}[{i}];'))
for i,(na,ca,kr) in enumerate([(46,10,113),(221,185,282),(390,354,451),(559,523,620),(728,692,795)]):
 for var,k in [(na,0),(ca,1),(kr,2)]:
  pat=rf'^const q{var}=([^;]+);$'; matches=list(re.finditer(pat,up,re.M));assert len(matches)==1,(var,len(matches));m=matches[0];up=up[:m.start()]+f'const q{var}=({m[1]})*PH.AVN[{k}];'+up[m.end():]
# Inactive and absent targets are not made active. Current factors are absolute relative to baseline.
up='const PH={SAN:[1,1,1,1,1],Atrium:[1,1,1,1,1],AVN:[1,1,1,1,1]};\n'+up
(R/'upstream_candidate.js').write_text(up)
c=read('ionic_ghk.c');i=c.index('static void prhs(');a,b=c[:i],c[i:]
b=once(b,'double v137=0.0029;','double v137=0.0029*p[7];');b=once(b,'double v58=0.0189;','double v58=0.0189*p[8];')
# V scaling at usage, not at table initialization; effective phenotype-dependent parameters stay native.
b=once(b,'v_IKs__GKs*v_IKs__KsCa','(v_IKs__GKs*p[4])*v_IKs__KsCa');b=once(b,'v_INaL__GNaL*((v_membrane__v-v_reversal_potentials__ENa))','(v_INaL__GNaL*p[5])*((v_membrane__v-v_reversal_potentials__ENa))')
# Add observations for validation only. Existing 20-element P buffer unchanged, V probe has its own 22-slot array.
b=once(b,'obs[(int)19.0]=dy[(int)0.0];','obs[(int)19.0]=dy[(int)0.0];\nobs[20]=v_IKs__IKs;obs[21]=v_INaL__INaL;')
(R/'ionic_ph01.c').write_text(a+b)
sol=read('solver_ghk.c').replace('#include "ionic_ghk.c"','#include "ionic_ph01.c"');sol=once(sol,'p[7]={5.4,1.8,1,1,1,1,1},vp[4]={5,.0321,11.7802,.000083757}','p[9]={5.4,1.8,1,1,1,1,1,1,1},vp[6]={5,.0321,11.7802,.000083757,1,1}')
sol+='''\nstatic double probe[5],probe_d[46];
int ph_probe_ptr(){return (int)probe;} int ph_probe_d_ptr(){return (int)probe_d;}
void ph_probe(int j){double obs[22],rates[46];int k=j<8?46*j:368+45*(j-8); if(j<8){prhs(t,y+k,0,p,probe_d,obs,rates);probe[0]=obs[4];probe[1]=obs[5]+obs[6]+obs[7];probe[2]=obs[8];probe[3]=obs[15];probe[4]=obs[13];}else{vrhs(y+k,vp,0,t,probe_d,rates,obs);probe[0]=obs[2];probe[1]=obs[3]+obs[17]+obs[18];probe[2]=obs[4];probe[3]=obs[20];probe[4]=obs[21];}}
'''
(R/'solver_ph01.c').write_text(sol)
compiler=shutil.which('clang');assert compiler,'clang with wasm32 target required to rebuild'
subprocess.run([compiler,'--target=wasm32','-O3','-msimd128','-ffp-contract=off','-fno-builtin','-nostdlib','-Wl,--no-entry','-Wl,--export-all','-Wl,--allow-undefined','-Wl,--export-memory','-o',str(R/'engine_ph01.wasm'),str(R/'solver_ph01.c')],check=True)
reg={'version':'PH-01a','status':'experimental_offline','parent':'v0.7c-RC6 / P4','targets':targets,'factor_semantics':'Remaining native parameter fraction; factors >1 increase native parameter. No dose conversion. Never rescale previously scaled values.','allowed_test_factors':[0.25,0.5,0.75,1,1.5,2], 'regions':{r:{k:dict(parameter=v[0],native=v[1],availability=v[2]) for k,v in x.items()} for r,x in regions.items()},'sources':{'Tomek2019':'https://doi.org/10.7554/eLife.48890','Crumb2016':'https://doi.org/10.1016/j.vascn.2016.03.009'},'presets':[{'id':'PHARM-IB-MEX-REF','label':'Mexiletine','status':'published_reference_pending_local_validation','regions':['Ventricle'],'factors':{'INaL':.46,'IKr':.91,'ICaL':.8},'experimental_concentration_uM':10,'reference':'Tomek2019 Fig 5C','limitations':'Static multichannel block, no binding kinetics or dose conversion; other regions not calibrated.'},{'id':'PHARM-III-DOF-REF','label':'Dofetilide','status':'published_reference_pending_local_validation','regions':['Ventricle'],'factors':{'IKr':.15},'experimental_concentration_uM':.1,'pacing_BCL_ms':4000,'reference':'Tomek2019 Fig 4A','limitations':'Approximate published 85% IKr block; EADs not prescribed, not TdP.'},{'id':'PHARM-IB-LID','label':'Lidocaine','status':'design_pending_quantitative_evidence','regions':[],'factors':None,'reference':'Crumb2016','limitations':'No selected percentages yet. Static sodium block cannot reproduce use/state dependence, preferential ischemic action or kinetics.'}], 'disease_candidates':[{'id':'LQT1-like','target':'IKs','direction':'decrease'},{'id':'LQT2-like','target':'IKr','direction':'decrease'},{'id':'LQT3-like','target':'INaL','direction':'increase'},{'id':'SQT1-like','target':'IKr','direction':'increase'}], 'disease_status':'Mechanism-only candidates; no validated mutation-specific severity; no QT claim until ECG validation.','provenance':{str(p.relative_to(R)):sha(p) for p in [R/'upstreamSource.js',R/'pvjSource.js',R/'ionic_ghk.c',R/'solver_ghk.c',R/'models/engine_ghk.wasm',*sorted((R/'models').glob('*.mmt')),R/'models/ventricular_pacing_adapted_model.txt']}}
reg['target_definitions']={
 'INa':{'molecular_target':'fast voltage-gated sodium current; Nav1.5 in working myocardium','endpoints':['upstroke dV/dt','activation latency','capture','conduction velocity']},
 'ICaL':{'molecular_target':'L-type Ca channels, native model conductance/permeability','endpoints':['nodal activation','conduction delay','APD90','Ca transient amplitude']},
 'IKr':{'molecular_target':'hERG/Kv11.1 (KCNH2)','endpoints':['APD90','repolarization','EAD candidates','refractoriness']},
 'IKs':{'molecular_target':'Kv7.1/KCNE1 (KCNQ1 complex)','endpoints':['APD90','rate response','repolarization reserve']},
 'INaL':{'molecular_target':'persistent/late sodium current','endpoints':['APD90','Na accumulation','Ca transient','EAD candidates']}}
reg['sources'].update({'EHRA2025':'https://doi.org/10.1093/europace/euaf076','LQT_review':'https://doi.org/10.1136/heartjnl-2020-318259','Channels_review':'https://doi.org/10.1152/physrev.00024.2019','Lidocaine1983':'https://pubmed.ncbi.nlm.nih.gov/6306139/'})
for d in reg['disease_candidates']:
 d.update({'status':'mechanism_candidate_not_validated','factors':None,'reference':'Channels_review'})
reg['presets'][2]['reference']='EHRA2025; Lidocaine1983; Crumb2016'
reg['presets'] += [dict(id='PHARM-IC-FLE',label='Flecainide',status='design_pending_quantitative_evidence',regions=[],factors=None,reference='Crumb2016; EHRA2025',limitations='Static INa scaling does not reproduce use-dependent binding or dissociation kinetics.'),dict(id='PHARM-IV-VER',label='Verapamil',status='design_pending_quantitative_evidence',regions=[],factors=None,reference='Crumb2016; EHRA2025',limitations='ICaL inhibition is only one part of the multichannel pharmacology.'),dict(id='PHARM-IA-QUI',label='Quinidine',status='design_pending_quantitative_evidence',regions=[],factors=None,reference='Crumb2016; EHRA2025',limitations='Combined blockade requires target-specific evidence.'),dict(id='PHARM-II-MET',label='Metoprolol',status='design_pending_autonomic_validation',regions=[],factors=None,reference='EHRA2025',limitations='Antagonism of adrenergic input, not a generic basal conductance reduction.')]
reg['scope']='Five core ionic targets only. Existing autonomic/electrolyte and Purkinje If/IK1 controls remain separate; not exposed through this planner yet.'
reg['preset_policy']='Named drugs locked in PH-01a. Dofetilide reference factor 0.15 lies outside the generic test range and requires its own validation. No drug-dose calculation.'
(R/'intervention_registry.json').write_text(json.dumps(reg,indent=2)+'\n')
print('Compiled candidate, registry written')
