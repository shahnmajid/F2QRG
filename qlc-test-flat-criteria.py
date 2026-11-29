import csv,importlib.util,sys,json
from pathlib import Path
spec=importlib.util.spec_from_file_location('qlc_enum',Path('qlc-enumerator.py'));m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
def criterion(g,q):
 N=[set(g.neighbors(x)) for x in range(g.n)]
 if q==0:return all(len(v)==2 for v in N)
 for x in range(g.n):
  for y in N[x]:
   for b in range(g.n):
    middle=N[x]&N[b]
    if len(middle)<2:continue
    for c in N[b]:
     coeff={int(v==y)^((1^int(v==c))&((len(N[v]&N[y]&N[c])&1)^int(c in N[x]))) for v in middle}
     if len(coeff)>1:return False
 return True
rows=[];checks=0;flat=[]
for r in csv.DictReader(open('examples/qlc_counts9.csv')):
 if not r.get('n','').isdigit():continue
 g=m.graph_from_graph6(r['graph6']);sysg=m.QLCSystem(g,method='linear');N=[set(g.neighbors(x)) for x in range(g.n)]
 for q,basis in sysg.linear_branches:
  values=[0]*len(sysg.variable_names)
  for (x,y,z),i in sysg.lambda_var.items():values[i]=q^int(x==z)
  predicted=criterion(g,q)
  actual=not any(sysg.curvature_numeric(e,values) for e in sysg.directed_edges)
  assert actual==predicted,(g.graph6(),q)
  checks+=1
  if actual:flat.append((g.n,g.graph6(),q))
 # Test return curvature for every alpha basis vector and pairwise sums.
 for q,basis in sysg.linear_branches:
  for bits in [0]+basis+[a^b for i,a in enumerate(basis) for b in basis[i+1:]]:
   values=[0]*len(sysg.variable_names)
   for (x,y,z),i in sysg.lambda_var.items():values[i]=q^int(x==z)
   for j,e in enumerate(sysg.alpha_var):values[sysg.alpha_var[e]]=(bits>>j)&1
   for x,y in sysg.directed_edges:
    axy=values[sysg.alpha_var[x,y]] if (x,y) in sysg.alpha_var else 0
    ayx=values[sysg.alpha_var[y,x]] if (y,x) in sysg.alpha_var else 0
    expected={(x,v,x,y) for v in N[x]&N[y]} if axy and ayx else set()
    expected=sysg.reduce_omega2_tensor_omega1(expected)
    actual={p for p in sysg.curvature_numeric((x,y),values) if p[0]==x and p[2]==x and p[3]==y}
    assert actual==expected,(g.graph6(),q,(x,y),bits)
 print('',end='',flush=True)
print('Checked inner criteria:',checks,'Flat inner:',flat,flush=True)
Path('qlc-flat-inner-through9.json').write_text(json.dumps({'inner_braidings_checked':checks,'flat_inner':flat},indent=2)+'\n')
