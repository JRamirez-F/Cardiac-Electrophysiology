"""Checkpoint 2.4a: independent baseline of Linder 2025 human SAN.
Requires run_checkpoint_2_2.py alongside this script (shared measurement code).
No Loewe equations or fitted parameters are imported. Source file is immutable.
"""
import argparse, csv, hashlib, json, platform, re
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import myokit
import myokit.formats
from run_checkpoint_2_2 import metrics, dump, plt

SHA='18401c61b7cc13b3b90d86e97598b61767ca29208ac9df180db84cde85d07ec5'
V='Membrane.V_ode'; CA='Ca_dynamics.Cai'; MOD='Rate_modulation_experiments.'
ION=['Nai_concentration.Nai', 'Ionic_values.Ki', CA,'Ca_dynamics.Ca_sub','Ca_dynamics.Ca_nsr','Ca_dynamics.Ca_jsr']
SIG=['cAMP.cAMP','PKA.PKA','PLBp.PLBp']
CUR=['i_f.i_f','i_CaT.i_CaT','i_CaL.i_CaL','i_Kr.i_Kr','i_Ks.i_Ks','i_NaCa.i_NaCa','i_NaK.i_NaK','i_KACh.i_KACh']
EXTRA=['i_f_y_gate.ANS_shift_i_f_y_gate','i_CaL.ANS_cond_i_CaL','i_CaL_dL_gate.ANS_shift_i_CaL_dL_gate','i_Ks.ANS_cond_i_Ks','i_Ks_n_gate.ANS_shift_i_Ks_n_gate','i_NaK.ANS_cond_i_NaK','Ca_SR_release.koCa','Ca_intracellular_fluxes.j_up','Ca_intracellular_fluxes.F_PLBp','cAMP.diff_cAMP','PLBp.diff_PLBp']
TARGET={'cycle_length_ms':813.,'APD90_ms':149.8,'rate_bpm':74.}


# Exact source revision; metadata-only repairs, not changes to MathML.
INTERFACE_FIXES = [
    ('i_f', 'cAMP', 'private_interface'),
    ('i_CaL', 'PKA', 'private_interface'),
    ('i_Ks', 'PKA', 'private_interface'),
    ('i_KACh', 'ACh_cas', 'private_interface'),
    ('Ca_buffering', 'kb_CM', 'public_interface'),
    ('Ca_buffering', 'kf_CM', 'public_interface'),
    ('Ca_buffering', 'fCMi', 'public_interface'),
]
NS = {'c': 'http://www.cellml.org/cellml/1.0#'}

def connection_errors(root):
    components = {c.get('name'): c for c in root.findall('c:component', NS)}
    variables = {(name, v.get('name')): v for name, c in components.items()
                 for v in c.findall('c:variable', NS)}
    parents = {}
    for group in root.findall('c:group', NS):
        if not any(r.get('relationship') == 'encapsulation'
                   for r in group.findall('c:relationship_ref', NS)):
            continue
        for parent in group.iter('{'+NS['c']+'}component_ref'):
            for child in parent.findall('c:component_ref', NS):
                parents[child.get('component')] = parent.get('component')
    errors = []
    for con in root.findall('c:connection', NS):
        mc = con.find('c:map_components', NS)
        a, b = mc.get('component_1'), mc.get('component_2')
        ia, ib = ('private_interface', 'public_interface') if parents.get(b) == a else (
            ('public_interface', 'private_interface') if parents.get(a) == b else
            ('public_interface', 'public_interface'))
        for mv in con.findall('c:map_variables', NS):
            x, y = mv.get('variable_1'), mv.get('variable_2')
            da = variables[a,x].get(ia, 'none')
            db = variables[b,y].get(ib, 'none')
            if {da, db} != {'in', 'out'}:
                errors.append([a,x,ia,da,b,y,ib,db])
    return errors

def repair_interfaces(raw):
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError('Unexpected source hash. Use the original uploaded Linder 2025 file.')
    original = ET.fromstring(raw)
    before = connection_errors(original)
    if len(before) != len(INTERFACE_FIXES):
        raise ValueError('Unexpected connection error count')
    fixed = raw
    edits = []
    for comp, var, attr in INTERFACE_FIXES:
        # Only edit the start tag of this variable, within its own component.
        cp = re.compile(rb'<component\s+name="'+comp.encode()+rb'"[^>]*>.*?</component>', re.S)
        matches = list(cp.finditer(fixed))
        if len(matches) != 1: raise ValueError('Unexpected component: '+comp)
        cm = matches[0]; block = cm.group()
        vp = re.compile(rb'<variable\b(?=[^>]*\bname="'+var.encode()+rb'")[^>]*/>')
        tags = list(vp.finditer(block))
        if len(tags) != 1: raise ValueError('Unexpected variable: '+comp+'.'+var)
        vm = tags[0]; old = vm.group()
        if re.search(rb'\b'+attr.encode()+rb'\s*=', old):
            raise ValueError('Interface already present: '+comp+'.'+var)
        new = old[:-2]+b' '+attr.encode()+b'="out"/>'
        start = cm.start()+vm.start(); end = cm.start()+vm.end()
        fixed = fixed[:start]+new+fixed[end:]
        edits.append({'component':comp,'variable':var,'attribute':attr,'old_effective_value':'none','new_value':'out','old_tag':old.decode(),'new_tag':new.decode()})
    repaired = ET.fromstring(fixed)
    after = connection_errors(repaired)
    if after: raise ValueError('Remaining interface errors: '+str(after))
    # Prove the only XML differences are the seven intended attributes.
    for comp,var,attr in INTERFACE_FIXES:
        node = repaired.find(f'c:component[@name="{comp}"]/c:variable[@name="{var}"]', NS)
        if node.attrib.pop(attr) != 'out': raise ValueError('Unexpected repair')
    if ET.tostring(original) != ET.tostring(repaired):
        raise ValueError('Unexpected XML changes outside the interface declarations')
    return fixed, {'source_sha256':SHA,'repaired_sha256':hashlib.sha256(fixed).hexdigest(),
        'edits':edits,'invalid_interface_pairs_before':before,'invalid_interface_pairs_after':after,
        'all_other_XML_unchanged':True,'MathML_unchanged':True,'source_unchanged':True}

def merge_component_connections(raw):
    """Merge the one duplicated unordered component pair, preserving both mappings."""
    from collections import Counter
    root = ET.fromstring(raw)
    def pairs(r):
        out = []
        for con in r.findall('c:connection', NS):
            mc = con.find('c:map_components', NS)
            out.append(tuple(sorted((mc.get('component_1'), mc.get('component_2')))))
        return Counter(out)
    def mappings(r):
        out = []
        for con in r.findall('c:connection', NS):
            mc = con.find('c:map_components', NS)
            a,b = mc.get('component_1'),mc.get('component_2')
            for mv in con.findall('c:map_variables', NS):
                out.append(tuple(sorted(((a,mv.get('variable_1')),(b,mv.get('variable_2'))))))
        return Counter(out)
    before = pairs(root)
    dup = {k:v for k,v in before.items() if v>1}
    if dup != {('ATPi','cAMP'):2}: raise ValueError('Unexpected duplicate component pairs: '+str(dup))
    # Exact, byte-preserving replacement of only the two connection blocks.
    blocks = list(re.finditer(rb'<connection>.*?</connection>', raw, re.S))
    found = []
    for match in blocks:
        el=ET.fromstring(match.group())
        mc=el.find('map_components')
        if tuple(sorted((mc.get('component_1'),mc.get('component_2')))) == ('ATPi','cAMP'):
            found.append(match)
    if len(found)!=2: raise ValueError('Unexpected ATPi/cAMP blocks')
    first, second=found
    e1,e2=map(lambda x:ET.fromstring(x.group()),found)
    if e1.find('map_components').attrib != {'component_1':'cAMP','component_2':'ATPi'} or e2.find('map_components').attrib != {'component_1':'ATPi','component_2':'cAMP'}:
        raise ValueError('Unexpected component orientation')
    if [v.attrib for v in e1.findall('map_variables')]!=[{'variable_1':'ATPi','variable_2':'ATPi'}] or [v.attrib for v in e2.findall('map_variables')]!=[{'variable_1':'cAMP','variable_2':'cAMP'}]:
        raise ValueError('Unexpected variable mappings')
    newline = b'\r\n' if b'\r\n' in first.group() else b'\n'
    merged = first.group().replace(b'    </connection>',b'    <map_variables variable_1="cAMP" variable_2="cAMP"/>'+newline+b'    </connection>')
    # Remove second block without touching any other XML element.
    fixed=raw[:first.start()]+merged+raw[first.end():second.start()]+raw[second.end():]
    new=ET.fromstring(fixed)
    if any(v>1 for v in pairs(new).values()): raise ValueError('Remaining duplicate component pairs')
    if mappings(root)!=mappings(new): raise ValueError('Variable mapping changed')
    if connection_errors(new): raise ValueError('Remaining interface errors')
    tag='{'+NS['c']+'}connection'
    # All non-connection elements must be exactly identical after parsing.
    if root.attrib!=new.attrib or [ET.tostring(x) for x in root if x.tag!=tag]!=[ET.tostring(x) for x in new if x.tag!=tag]:
        raise ValueError('Unexpected non-connection XML changes')
    # All unrelated connection blocks also remain identical.
    def unrelated(r):
        return [ET.tostring(x).strip() for x in r.findall('c:connection',NS) if tuple(sorted(x.find('c:map_components',NS).attrib.values()))!=('ATPi','cAMP')]
    if unrelated(root)!=unrelated(new): raise ValueError('Unexpected unrelated connection changes')
    return fixed, {'duplicate_pair':['ATPi','cAMP'],'connection_blocks_before':sum(before.values()),'connection_blocks_after':sum(pairs(new).values()),'variable_mappings_preserved':sum(mappings(new).values()),'duplicate_pairs_after':0,'all_non_connection_XML_unchanged':True,'original_blocks':[first.group().decode(),second.group().decode()],'merged_block':merged.decode(),'repaired_sha256':hashlib.sha256(fixed).hexdigest()}


# CellML 1.0 standard unit names. Local definitions take precedence.
BUILTIN_UNITS = set('ampere becquerel candela celsius coulomb dimensionless farad gram gray henry hertz joule katal kelvin kilogram litre liter lumen lux metre meter mole newton ohm pascal radian second siemens sievert steradian tesla volt watt weber'.split())

def undefined_units(root):
    """Audit unit references in definitions, variables and MathML constants."""
    global_units = {u.get('name') for u in root.findall('c:units', NS)} | BUILTIN_UNITS
    q = '{'+NS['c']+'}'
    def scan(node, known, scope):
        errors=[]
        for e in node.iter():
            for attr, val in e.attrib.items():
                if attr in ('units', q+'units') and val not in known:
                    errors.append({'scope':scope,'element':e.tag.split('}')[-1],'unit':val})
        return errors
    result=[]
    for node in root:
        if node.tag == q+'component':
            local = {u.get('name') for u in node.findall('c:units',NS)}
            result.extend(scan(node, global_units | local, node.get('name')))
        else:
            result.extend(scan(node, global_units, 'model'))
    return result

def repair_units(raw):
    """Declare reciprocal nanomolar and correct the one misspelled unit label."""
    from collections import Counter
    original=ET.fromstring(raw)
    before=undefined_units(original)
    if Counter(x['unit'] for x in before)!=Counter({'per_nanomolar':4,'nonomolar':1}):
        raise ValueError('Unexpected undefined unit references: '+str(before))
    # The existing nanomolar definition is the authority for the reciprocal.
    n=original.find('c:units[@name="nanomolar"]', NS)
    if n is None or [u.attrib for u in n.findall('c:unit',NS)] != [{'prefix':'nano','units':'mole'},{'exponent':'-1','units':'litre'}]:
        raise ValueError('Unexpected nanomolar definition')
    anchor=b'    <units name="per_millimolar">'
    nl=b'\r\n' if b'\r\n' in raw else b'\n'
    addition=nl.join([b'    <units name="per_nanomolar">', b'        <unit exponent="-1" units="nanomolar"/>', b'    </units>', b''])
    typo=b'cellml:units="nonomolar"'
    correct=b'cellml:units="nanomolar"'
    if raw.count(anchor)!=1 or raw.count(typo)!=1:
        raise ValueError('Unexpected source unit encoding')
    fixed=raw.replace(anchor,addition+anchor,1).replace(typo,correct,1)
    revised=ET.fromstring(fixed)
    after=undefined_units(revised)
    if after:raise ValueError('Remaining undefined unit references: '+str(after))
    # Independently reverse only the permitted changes at XML level.
    q='{'+NS['c']+'}'
    math='{http://www.w3.org/1998/Math/MathML}'
    added=revised.find('c:units[@name="per_nanomolar"]',NS)
    if added is None or [u.attrib for u in added.findall('c:unit',NS)] != [{'exponent':'-1','units':'nanomolar'}]:
        raise ValueError('Unexpected reciprocal unit definition')
    revised.remove(added)
    old_typo=[e for e in original.iter(math+'cn') if e.get(q+'units')=='nonomolar']
    old_numbers=list(original.iter(math+'cn')); new_numbers=list(revised.iter(math+'cn'))
    if len(old_numbers)!=len(new_numbers) or len(old_typo)!=1:raise ValueError('Unexpected MathML structure')
    idx=old_numbers.index(old_typo[0]); corrected=new_numbers[idx]
    if corrected.get(q+'units')!='nanomolar' or (corrected.text or '').strip()!='0':raise ValueError('Unexpected typo context')
    corrected.set(q+'units','nonomolar')
    if ET.tostring(original)!=ET.tostring(revised):raise ValueError('Unexpected changes beyond unit declaration and typo')
    return fixed, {'undefined_before':before,'undefined_after':after,'added_unit':{'name':'per_nanomolar','reference':'nanomolar','exponent':-1},'corrected_unit_label':{'old':'nonomolar','new':'nanomolar','component':'i_KACh','literal':0},'all_other_XML_unchanged':True,'all_numeric_literals_unchanged':True,'repaired_sha256':hashlib.sha256(fixed).hexdigest()}

def patch_alpha(m):
    """N/(B+K/x) -> N*x/(B*x+K), in both branches of alpha_a."""
    v=m.get('i_KACh_a_gate.alpha_a'); old=v.rhs(); replacements={}; audit=[]
    for inp, k_expected, b_expected, limit in [('ACh',1.2155e-6,1.,0.025641),('ACh_cas',0.00568561,139.301,0.)]:
        a=m.get(MOD+inp); matches=[]
        for ex in old.walk():
            if not isinstance(ex,myokit.Divide):continue
            num, den=ex[0],ex[1]
            if not isinstance(den,myokit.Plus) or not isinstance(den[1],myokit.Divide):continue
            b,k,x=den[0],den[1][0],den[1][1]
            if myokit.Name(a) not in x.references():continue
            if not np.isclose(k.eval(),k_expected,rtol=1e-12) or not np.isclose(b.eval(),b_expected,rtol=1e-12):continue
            matches.append((ex,num,b,k,x))
        if len(matches)!=1:raise ValueError('Unexpected alpha_a branch '+inp+': '+old.code())
        ex,num,b,k,x=matches[0]
        new=myokit.Divide(myokit.Multiply(num,x),myokit.Plus(myokit.Multiply(b,x),k))
        replacements[ex]=new; checks=[]; orig=a.rhs()
        try:
            for c in (0.001,0.1,1.,10.,100.,1000.,10000.):
                a.set_rhs(myokit.Number(c,a.unit())); u,w=ex.eval(),new.eval()
                if not np.isclose(u,w,atol=1e-14,rtol=1e-12):raise ValueError('Positive concentration equivalence failed')
                checks.append({'ACh_nM':c,'old_fraction':u,'new_fraction':w})
            a.set_rhs(myokit.Number(0,a.unit()))
            if new.eval()!=0:raise ValueError('Unexpected zero limit of fractional term')
        finally:a.set_rhs(orig)
        audit.append({'input':a.qname(),'old_fraction':ex.code(),'new_fraction':new.code(),'alpha_a_zero_limit_per_s':limit,'checks':checks})
    v.set_rhs(old.clone(subst=replacements)); m.validate()
    mode=m.get(MOD+'ANS'); orig=mode.rhs()
    try:
        for i,limit in [(0,.025641),(1,0.)]:
            mode.set_rhs(myokit.Number(i,mode.unit()))
            if not np.isclose(v.eval(),limit,atol=1e-14,rtol=0):raise ValueError('Incorrect full alpha_a zero limit')
    finally:mode.set_rhs(orig)
    return {'variable':v.qname(),'original':old.code(),'regularized':v.rhs().code(),'branches':audit,'source_unchanged':True}

def split_log_signals(model, signals, derivative_name):
    """Myokit logs states, bound variables, intermediates and derivatives, not constants."""
    dynamic, constants = [], []
    for n in signals:
        if n != derivative_name and model.get(n).is_constant():
            constants.append(n)
        else:
            dynamic.append(n)
    return dynamic, constants


def assemble_record(log, dynamic, constants, time_name):
    z={n:np.asarray(log[n],dtype=float) for n in dynamic}
    t=z[time_name]
    if not len(t):raise ValueError('Empty recording')
    for n,value in constants.items():
        z[n]=np.full(t.shape,value,dtype=float)
    if any(a.shape != t.shape for a in z.values()):raise ValueError('Recording shape mismatch')
    return z


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cellml',type=Path);p.add_argument('--out',type=Path,default=Path('checkpoint_2_4a_v5_results'));p.add_argument('--check-only',action='store_true',help='Import, regularize, compile and test actual recording in both modes without conditioning');a=p.parse_args()
    if a.out.exists():
        base=a.out; i=2
        while a.out.exists():
            a.out=base.with_name(base.name+'_'+str(i)); i+=1
        print('Existing output preserved; using',a.out,flush=True)
    if hashlib.sha256(a.cellml.read_bytes()).hexdigest()!=SHA:raise ValueError('Unexpected source hash. Use the uploaded Linder 2025 version.')
    fixed, interface_audit = repair_interfaces(a.cellml.read_bytes())
    fixed, merge_audit = merge_component_connections(fixed)
    interface_audit['interface_only_sha256']=interface_audit.pop('repaired_sha256')
    interface_audit['interface_only_all_other_XML_unchanged']=interface_audit.pop('all_other_XML_unchanged')
    interface_audit['connection_merge']=merge_audit
    fixed, unit_audit = repair_units(fixed)
    interface_audit['unit_repair']=unit_audit
    interface_audit['MathML_unchanged']=False  # One unit label changed; no numeric or operator changes.
    interface_audit['MathML_numeric_literals_and_operators_unchanged']=True
    interface_audit['repaired_sha256']=hashlib.sha256(fixed).hexdigest()
    a.out.mkdir(parents=True)
    repaired_path = a.out/'Linder_2025_import_repaired.cellml'
    repaired_path.write_bytes(fixed)
    dump(a.out/'cellml_interface_repair.json',interface_audit)
    print('Seven interfaces repaired, duplicate ATPi/cAMP connection merged, reciprocal nanomolar defined and unit typo corrected. Original source and numerical literals unchanged.',flush=True)
    m=myokit.formats.importer('cellml').model(str(repaired_path));m.validate()
    if m.binding('pace') is not None or len(list(m.states()))!=35:raise ValueError('Unexpected pacing or state count')
    for n,u in [(m.time().qname(),'s'),(V,'mV'),(CA,'mM')]:
        if m.get(n).unit()!=myokit.parse_unit(u):raise ValueError('Unexpected units: '+n)
    flags={n:float(m.get(n).eval()) for n in [MOD+x for x in ['ANS','ACh','Iso_1_uM','ACh_cas','Iso_cas']]+['Membrane.clamp_mode','Nai_concentration.Nai_clamp','i_Ks.VW_IKs','Ionic_values.Cao','Ionic_values.Ko','Ionic_values.Nao']}
    if any(flags[n]!=0 for n in [MOD+x for x in ['ANS','ACh','Iso_1_uM','ACh_cas','Iso_cas']]+['Membrane.clamp_mode']):raise ValueError('Unexpected source defaults')
    (a.out/'imported_model.txt').write_text(m.code(),encoding='utf-8')
    patch=patch_alpha(m);dump(a.out/'numerical_regularization.json',patch)
    (a.out/'regularized_model.txt').write_text(m.code(),encoding='utf-8')
    # Fail early for unresolved expressions before compiling or conditioning.
    checks={}
    for mode in (0,1):
        mm=m.clone(); flag=mm.get(MOD+'ANS');flag.set_rhs(myokit.Number(mode,flag.unit()));mm.validate()
        dy=np.asarray(mm.evaluate_derivatives(),float)
        if len(dy)!=35 or not np.isfinite(dy).all():raise ValueError('Invalid initial derivatives in ANS mode '+str(mode))
        checks[str(mode)]={'finite_initial_derivatives':len(dy)}
    dump(a.out/'import_preflight.json',{'status':'IMPORT_AND_RHS_PASS','state_count':35,'modes':checks})
    print('Myokit import and initial RHS evaluation passed in both ANS modes.',flush=True)
    names=[v.qname() for v in m.states()];initial=m.initial_values(as_floats=True);tn=m.time().qname();dn='dot('+V+')'
    available={v.qname() for v in m.variables(deep=True)}
    ion=[n for n in ION if n in available]
    for n in [V,CA]+SIG+CUR: m.get(n)
    extras=[n for n in EXTRA if n in available]
    signals=list(dict.fromkeys([tn,dn]+names+ion+SIG+CUR+extras))
    log_signals, constant_signals = split_log_signals(m, signals, dn)
    # Only ANS changes between branches. Evaluate derived constants using a
    # clone configured exactly like the corresponding Simulation.
    mode_constants={}
    for mode in (0,1):
        mm=m.clone(); flag=mm.get(MOD+'ANS'); flag.set_rhs(myokit.Number(mode,flag.unit())); mm.validate()
        mode_constants[mode]={n:float(mm.get(n).eval()) for n in constant_signals}
        if not all(np.isfinite(x) for x in mode_constants[mode].values()):
            raise ValueError('Nonfinite constant in mode '+str(mode))
    logging_audit={'dynamic_log_signals':log_signals,'constant_signals':constant_signals,
        'constant_values_by_ANS':mode_constants,'constant_recording':'Broadcast evaluated mode-specific constants to actual sampled time grid; no model changes.'}
    dump(a.out/'logging_registry.json',logging_audit)
    print('Recording plan:',len(log_signals),'loggable signals;',len(constant_signals),'constants:',', '.join(constant_signals),flush=True)
    report={'profile':'SAN-LINDER-2025-REF-CANDIDATE','source_sha256':SHA,'interface_repair':interface_audit,'paper':'https://doi.org/10.1113/JP287557','source_workspace':'https://models.physiomeproject.org/workspace/c65','source_defaults':flags,'regularization':patch,'state_count':len(names),'units':{n:str(m.get(n).unit()) for n in ion+SIG+CUR+extras},'python':platform.python_version(),'myokit':myokit.__version__,'numpy':np.__version__,'target_extended_baseline':TARGET,'conditioning_s':[300,600],'branches':{},'registry_evaluation_errors':{},'logging_registry':logging_audit}
    with (a.out/'variable_registry.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['qname','unit','state','initial_value','rhs','constant_value','binding'])
        for v in m.variables(deep=True):
            val=''
            if v.is_constant():
                try:val=float(v.eval())
                except Exception as e:report['registry_evaluation_errors'][v.qname()]=str(e);val='EVALUATION_ERROR'
            w.writerow([v.qname(),str(v.unit()),v.is_state(),initial[names.index(v.qname())] if v.is_state() else '',v.rhs().code(),val,v.binding() or ''])
    def sim(mode,state,fine=False):
        s=myokit.Simulation(m,None);s.set_constant(MOD+'ANS',mode);s.set_state(state)
        s.set_tolerance(abs_tol=1e-11 if fine else 1e-9,rel_tol=1e-10 if fine else 1e-8);s.set_max_step_size(.0001 if fine else .001);return s
    def record(s,mode,fine=False,duration=12):
        d=s.run(duration,log=log_signals,log_interval=.00005 if fine else .0001).npview()
        z=assemble_record(d,log_signals,mode_constants[mode],tn)
        t=(z[tn]-z[tn][0])*1000;v=z[V]
        if not all(np.isfinite(x).all() for x in z.values()):raise ValueError('Nonfinite signal')
        if any(z[n].min()<=0 for n in ion+['cAMP.cAMP']):raise ValueError('Nonpositive concentration')
        rows,_=metrics(t,v,z[CA]*1e6,z[dn]/1000)
        mean={k:float(np.mean([r[k] for r in rows])) for k in rows[0] if k not in ('peak_time_ms','MDP_time_ms','rate_bpm') and all(r[k] is not None for r in rows)} if rows else {}
        if 'cycle_length_ms' in mean:mean['rate_bpm']=60000/mean['cycle_length_ms']
        ix=np.flatnonzero((v[:-1]<-40)&(v[1:]>=-40));phase=[]
        for i in ix:
            f=(-40-v[i])/(v[i+1]-v[i]);phase.append({n:float(z[n][i]+f*(z[n][i+1]-z[n][i])) for n in names})
        r={'mean':mean,'cycles':rows,'phase_crossings':len(phase),'phase_delta_last_two':{n:phase[-1][n]-phase[-2][n] for n in names} if len(phase)>1 else None,'ranges':{n:[float(z[n].min()),float(z[n].max())] for n in ion+SIG+CUR+extras},'signal_means':{n:float(z[n].mean()) for n in SIG+extras},'voltage_range_mV':[float(v.min()),float(v.max())]}
        return z,r
    # Exercise the identical recorder used in long runs, not LOG_NONE alone.
    for mode in (0,1):
        smoke=sim(mode,initial)
        zz,qq=record(smoke,mode,duration=2)
        if not np.isfinite(smoke.state()).all():raise ValueError('Nonfinite smoke test state in ANS mode '+str(mode))
        checks[str(mode)].update({'compiled_smoke_test_s':2,'recorded_samples':len(zz[tn]),
            'recorded_signals':len(zz),'recorded_constants':mode_constants[mode]})
        print('ANS',mode,': compiled integration and recording passed',flush=True)
    dump(a.out/'import_preflight.json',{'status':'IMPORT_RHS_AND_RECORDING_PASS','state_count':35,'modes':checks})
    print('Compiled 2-second simulation and full signal recording passed in both ANS modes.',flush=True)
    if a.check_only:return
    traces={}
    for mode,label in [(0,'legacy'),(1,'extended')]:
        print('Conditioning',label,flush=True);s=sim(mode,initial);r={};report['branches'][label]=r
        for stop in (300,600):
            s.run(300,log=myokit.LOG_NONE);state=s.state();now=s.time();z,q=record(s,mode);r[str(stop)]=q;s.set_state(state);s.set_time(now)
            print(label,stop,q['mean'],flush=True);dump(a.out/'linder_summary.json',report)
        r['state_after_600s']=dict(zip(names,map(float,state)));dump(a.out/(label+'_state_after_600s.json'),r['state_after_600s'])
        f=sim(mode,state,True);f.set_time(now);zz,qf=record(f,mode,True);r['refined']=qf
        if not np.allclose(z[tn],zz[tn][::2],rtol=0,atol=1e-9):raise ValueError('Solver grid mismatch')
        r['common_grid_discrepancies']={'voltage_max_mV':float(np.max(np.abs(z[V]-zz[V][::2]))),'calcium_max_nM':float(np.max(np.abs(z[CA]-zz[CA][::2]))*1e6),'signaling_max_native_units':{n:float(np.max(np.abs(z[n]-zz[n][::2]))) for n in SIG}}
        r['model_file_mode']=mode;mm=m.clone();mm.get(MOD+'ANS').set_rhs(myokit.Number(mode,mm.get(MOD+'ANS').unit()));mm.set_initial_values(state);(a.out/(label+'.mmt')).write_text(mm.code(),encoding='utf-8')
        np.savez_compressed(a.out/(label+'_refined.npz'),**zz);traces[label]=zz
        dump(a.out/'linder_summary.json',report)
    report['extended_difference_from_published']={k:report['branches']['extended']['refined']['mean'][k]-v for k,v in TARGET.items() if k in report['branches']['extended']['refined']['mean']};dump(a.out/'linder_summary.json',report)
    groups=[(V,'Vm (mV)',1),(CA,'Cytosolic Ca (nM)',1e6),(SIG[0],'cAMP (µM)',1000),(SIG[1],'PKA activity (model units)',1),(SIG[2],'PLB phosphorylation (fraction)',1)]
    fig,ax=plt.subplots(len(groups),1,figsize=(11,11),sharex=True)
    for aa,(n,l,scale) in zip(ax,groups):
        for label,z in traces.items():
            t=(z[tn]-z[tn][0])*1000; ix=t<6000;aa.plot(t[ix],z[n][ix]*scale,label=label,lw=1)
        aa.set_ylabel(l);aa.grid(alpha=.2);aa.legend()
    ax[-1].set_xlabel('Time after conditioning (ms; phases not aligned)');fig.tight_layout();fig.savefig(a.out/'linder_baseline.png',dpi=150);plt.close(fig)
    print('Done:',a.out.resolve(),flush=True)
if __name__=='__main__':main()
