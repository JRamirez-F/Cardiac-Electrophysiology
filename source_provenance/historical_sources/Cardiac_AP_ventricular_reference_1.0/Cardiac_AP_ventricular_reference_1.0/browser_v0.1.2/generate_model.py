"""Deterministic restricted Myokit-text -> JS translator for the frozen model.
Only supports the expression grammar present in this source; fails on unknown syntax.
Units are source annotations; numerical units are not rescaled.
"""
import ast, re, json, hashlib, argparse
from pathlib import Path
EXPECTED='60fe6dd412bbef25a433a9e641fce129665b18f89d1b66889907416f67d97a97'
STATE_HASH='d73adfd3945f41bc20d9c8ede0c5b8ec70f33df7e2b659c2db0da500a6fb1d58'
PARAMS={'extracellular.ko':0,'IKr.GKr_b':1,'INa.GNa':2,'ICaL.PCa_b':3}
OBS=['membrane.v','intracellular_ions.cai','INa.INa','ICaL.ICaL','IKr.IKr','INa.m','INa.h','INa.j','INa.hp','INa.jp','INa.fINap','intracellular_ions.ki','intracellular_ions.cli','intracellular_ions.nai','IKr.O','membrane.Istim','intracellular_ions.cajsr','ICaL.ICaNa','ICaL.ICaK']
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('model',type=Path);p.add_argument('state',type=Path);p.add_argument('--out',type=Path,default=Path(__file__).with_name('model.js'));a=p.parse_args()
 assert digest(a.model)==EXPECTED,'Unexpected model hash';assert digest(a.state)==STATE_HASH,'Unexpected state hash'
 state=json.loads(a.state.read_text()); names=list(state); idx={n:i for i,n in enumerate(names)}; eq={}; rhs={}; bindings={}; comp=None
 for line in a.model.read_text().splitlines():
  if line.startswith('[['):continue
  if re.fullmatch(r'\[\w+\]',line):comp=line[1:-1];continue
  if not comp or not line or line[0].isspace() or line.startswith('#'):continue
  m=re.fullmatch(r'(dot\(\w+\)|\w+)\s*=\s*(.+)',line)
  if not m:raise ValueError(line)
  lhs,expr=m.groups(); k=comp+'.'+(lhs[4:-1] if lhs.startswith('dot(') else lhs)
  expr=re.sub(r'\s*\[[^\]]+\]','',expr)
  if ' bind ' in expr:expr,b=expr.split(' bind ');bindings[k]=b
  (rhs if lhs.startswith('dot(') else eq)[k]=ast.parse(expr.replace('^','**'),mode='eval').body
 assert set(rhs)==set(names) and len(names)==45
 assert len(eq)+len(rhs)==432,(len(eq),len(rhs))
 def q(n,c):
  if isinstance(n,ast.Name):return c+'.'+n.id
  if isinstance(n,ast.Attribute) and isinstance(n.value,ast.Name):return n.value.id+'.'+n.attr
  raise ValueError(ast.dump(n))
 def ident(k):return 'v_'+k.replace('.','__')
 def emit(n,c,dep,ghk=None):
  if isinstance(n,ast.Constant) and type(n.value) in (int,float):return repr(n.value)
  if isinstance(n,(ast.Name,ast.Attribute)):
   k=q(n,c)
   if ghk and k=='membrane.vffrt':return ghk
   if k not in eq and k not in idx:raise ValueError(k)
   dep.add(k);return ident(k)
  if isinstance(n,ast.UnaryOp):return '('+{ast.USub:'-',ast.UAdd:'+'}[type(n.op)]+emit(n.operand,c,dep,ghk)+')'
  if isinstance(n,ast.BinOp):
   # Analytic continuation of vffrt / (exp(z*vfrt)-1), only for the known GHK terms.
   if isinstance(n.op,ast.Div) and not ghk:
    d=n.right
    if isinstance(d,ast.BinOp) and isinstance(d.op,ast.Sub) and isinstance(d.left,ast.Call) and isinstance(d.left.func,ast.Name) and d.left.func.id=='exp' and isinstance(d.right,ast.Constant) and d.right.value==1:
     arg=d.left.args[0];z=None
     if isinstance(arg,ast.Attribute) and q(arg,c)=='membrane.vfrt':z=1
     elif isinstance(arg,ast.BinOp) and isinstance(arg.op,ast.Mult) and isinstance(arg.left,ast.Constant) and isinstance(arg.right,ast.Attribute) and q(arg.right,c)=='membrane.vfrt':z=arg.left.value
     if z and any(isinstance(x,ast.Attribute) and q(x,c)=='membrane.vffrt' for x in ast.walk(n.left)):
      dep.update(['membrane.vfrt','physical_constants.F']);return emit(n.left,c,dep,f'(v_physical_constants__F/{z}*exprel({z}*v_membrane__vfrt))')
   x=emit(n.left,c,dep,ghk);y=emit(n.right,c,dep,ghk)
   if isinstance(n.op,ast.Pow):return f'Math.pow({x},{y})'
   return '('+x+{ast.Add:'+',ast.Sub:'-',ast.Mult:'*',ast.Div:'/'}[type(n.op)]+y+')'
  if isinstance(n,ast.Compare) and len(n.ops)==1:return '('+emit(n.left,c,dep,ghk)+{ast.Eq:'===',ast.GtE:'>=',ast.Lt:'<'}[type(n.ops[0])]+emit(n.comparators[0],c,dep,ghk)+')'
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Name):
   v=[emit(x,c,dep,ghk) for x in n.args];f=n.func.id
   if f=='piecewise':
    assert len(v)%2==1
    out=v[-1]
    for i in range(len(v)-3,-1,-2):out=f'({v[i]}?{v[i+1]}:{out})'
    return out
   if f in ['exp','sqrt','log']:return 'Math.'+f+'('+','.join(v)+')'
  raise ValueError(ast.dump(n))
 defs={}; deps={}
 for k,n in eq.items():
  d=set();v=emit(n,k.split('.')[0],d);defs[k]=v;deps[k]=d
 # topological order, with states provided as inputs
 order=[];done=set(names);visiting=set()
 def visit(k):
  if k in done:return
  if k in visiting:raise ValueError('cycle '+k)
  visiting.add(k)
  for d in sorted(deps[k]):visit(d)
  visiting.remove(k);done.add(k);order.append(k)
 for k in eq:visit(k)
 # fold only fixed constants, not intervention-dependent expressions.
 fixed=set(); const=[]; dynamic=[]
 for k in order:
  if k not in PARAMS and k not in bindings and deps[k]<=fixed:fixed.add(k);const.append(k)
  else:dynamic.append(k)
 lines=['// Generated from hash-verified ToR-ORd-dynCl pacing-adapted equations.',
 '// Source: Tomek et al. 2019/2020; https://github.com/jtmff/torord ; GPL-3.0 upstream.',
 '"use strict";', 'function exprel(x){return x===0?1:x/Math.expm1(x);}',
 'const STATE_NAMES='+json.dumps(names)+';', 'const INITIAL='+json.dumps(list(state.values()))+';',
 'const OBS_NAMES='+json.dumps(OBS)+';', 'const DEFAULT_PARAMS=[5,0.0321,11.7802,0.000083757];']
 for k in const:lines.append('const '+ident(k)+'='+defs[k]+';')
 lines.append('function evaluate(y,p,pace,t,dy,rate,obs){')
 for k,i in idx.items():lines.append(f'const {ident(k)}=y[{i}];')
 for k in dynamic:
  v=f'p[{PARAMS[k]}]' if k in PARAMS else {'pace':'pace','time':'t'}[bindings[k]] if k in bindings else defs[k]
  lines.append('const '+ident(k)+'='+v+';')
 linear=[]
 for k,n in rhs.items():
  c=k.split('.')[0];d=set();s=emit(n,c,d);i=idx[k];lines.append(f'dy[{i}]={s};')
  # Detect (target - state)/tau, excluding any target/tau depending on that state.
  if isinstance(n,ast.BinOp) and isinstance(n.op,ast.Div) and isinstance(n.left,ast.BinOp) and isinstance(n.left.op,ast.Sub) and isinstance(n.left.right,ast.Name) and q(n.left.right,c)==k:
   dd=set();target=emit(n.left.left,c,dd);tau=emit(n.right,c,dd)
   def depends(v):return v==k or (v in deps and any(depends(w) for w in deps[v]))
   if not any(depends(w) for w in dd):linear.append(i);lines.append(f'rate[{i}]=1/({tau});');continue
  lines.append(f'rate[{i}]=0;')
 lines.append('if(obs){')
 for i,k in enumerate(OBS):lines.append(f'obs[{i}]={ident(k)};')
 lines+=['obs[OBS_NAMES.length]=dy[0];','}', '}', 'const LINEAR='+json.dumps(linear)+';', 'globalThis.CardiacModel={STATE_NAMES,INITIAL,OBS_NAMES,DEFAULT_PARAMS,evaluate,LINEAR};']
 a.out.write_text('\n'.join(lines)+'\n');print(len(names),len(eq),len(const),len(linear),a.out)
if __name__=='__main__':main()
