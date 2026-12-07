from pathlib import Path
s=Path('ionic_pure_math.c').read_text()
s=s.replace('table_prhs[NT][47]','table_prhs[NT][51]').replace('table_vrhs[NT][39]','table_vrhs[NT][43]')
p=['exp(((1.0*y[(int)0.0])*v23))','exp(((2.0*y[(int)0.0])*v23))','exprel(((1.0*y[(int)0.0])*v23))','exprel(((2.0*y[(int)0.0])*v23))']
v=['exp(((1.0*v_membrane__vfrt)))','exp(((2.0*v_membrane__vfrt)))','exprel((1.0*v_membrane__vfrt))','exprel((2.0*v_membrane__vfrt))']
for region,offset,exprs,anchor in [('prhs',47,p,'table_prhs[row][46]=v290;'),('vrhs',39,v,'table_vrhs[row][38]=v_Ito__tiS_b;')]:
  init=[]
  for i,expr in enumerate(exprs):
   init.append(f'table_{region}[row][{offset+i}]='+expr.replace('y[(int)0.0]','voltage')+';')
  s=s.replace(anchor,anchor+'\n'+'\n'.join(init))
start=s.index('static void prhs'); mid=s.index('static void vrhs'); a,b,c=s[:start],s[start:mid],s[mid:]
for i,expr in enumerate(p):
 assert expr in b,expr
 b=b.replace(expr,f'(use_table?interp(ta,tb,tc,td,{47+i},w0,w1,w2,w3):{expr})')
for i,expr in enumerate(v):
 assert expr in c,expr
 c=c.replace(expr,f'(use_table?interp(ta,tb,tc,td,{39+i},w0,w1,w2,w3):{expr})')
c=c.replace('exp(v_membrane__vfrt)','(use_table?interp(ta,tb,tc,td,39,w0,w1,w2,w3):exp(v_membrane__vfrt))')
Path('ionic_ghk.c').write_text(a+b+c)
Path('solver_ghk.c').write_text(Path('solver_guard.c').read_text().replace('#include "ionic_tables.c"','#include "ionic_ghk.c"'))
