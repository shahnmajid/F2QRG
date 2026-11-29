"""Compact full star-QLC alpha catalogue for connected cyclic Cayley graphs."""
import argparse,collections,importlib.util,json,math,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('enumerator',ROOT/'qlc-enumerator.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
def kernel(rows,n):
 piv={}
 for row in rows:
  while row:
   i=row.bit_length()-1
   if i not in piv:piv[i]=row;break
   row^=piv[i]
 basis=[]
 for f in range(n):
  if f in piv:continue
  v=1<<f
  for i,row in sorted(piv.items()):
   if (row&v).bit_count()%2:v|=1<<i
  assert all((r&v).bit_count()%2==0 for r in rows);basis.append(v)
 return basis
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--min-n',type=int,default=2)
parser.add_argument('--max-n',type=int,default=9)
parser.add_argument('--labelg',default=str(ROOT/'nauty/labelg'))
parser.add_argument('--output',type=Path,default=Path('qlc-cyclic-catalogue9.json'))
args=parser.parse_args()
if not 2<=args.min_n<=args.max_n<=13:parser.error('require 2 <= min-n <= max-n <= 13')
candidates=[]
for n in range(args.min_n,args.max_n+1):
 pairs=[{i,(-i)%n} for i in range(1,n//2+1)]
 for mask in range(1,1<<len(pairs)):
  C=sorted(set().union(*(pairs[i] for i in range(len(pairs)) if mask>>i&1)))
  if math.gcd(n,*C)!=1:continue
  g=m.Graph(n,tuple({tuple(sorted((x,(x+i)%n))) for x in range(n) for i in C}));candidates.append((n,C,g))
r=subprocess.run([args.labelg,'-q'],input='\n'.join(g.graph6() for n,C,g in candidates)+'\n',text=True,capture_output=True,check=True)
best={}
for (n,C,g),code in zip(candidates,r.stdout.splitlines()):
 if code not in best or tuple(C)<tuple(best[code][1]):best[code]=(n,C,g)
records=[]
for n,C,g in sorted(best.values(),key=lambda v:(v[0],len(v[1]),v[1])):
 N=[set(g.neighbors(x)) for x in range(n)];qs=[]
 if all(len(v)%2==0 for v in N):qs.append(0)
 if all(len(N[x]&N[z])%2==0 for x in range(n) for z in range(x+1,n)):qs.append(1)
 entries=[]
 for q in qs:
  edges=[e for e in g.directed_edges() if N[e[0]]&N[e[1]]];idx={e:i for i,e in enumerate(edges)};rows=[]
  for x in range(n):
   for u in N[x]:
    for w in N[x]&N[u]:
     row=(1<<idx[x,w])^(1<<idx[u,x])
     if q:
      for y in N[x]&N[w]:row^=1<<idx[y,x]
     rows.append(row)
  fullbasis=kernel(rows,len(edges))
  fullsupports=[{i:[x for x in range(n) if (x,(x+i)%n) in idx and v>>idx[x,(x+i)%n]&1] for i in C} for v in fullbasis]
  rows += [(1<<idx[x,y])^(1<<idx[y,x]) for x,y in edges if x<y]
  basis=kernel(rows,len(edges));supports=[{i:[x for x in range(n) if (x,(x+i)%n) in idx and v>>idx[x,(x+i)%n]&1] for i in C} for v in basis]
  if not basis:form='0'
  elif len(basis)==1 and basis[0]==(1<<len(edges))-1:form='tD_i'
  else:form='characteristic-functions'
  # Independently validate each kernel generator using the original full tensor equations.
  system=m.QLCSystem(g);values=[False]*len(system.variable_names)
  for (x,y,z),j in system.lambda_var.items():values[j]=bool(q^(x==z))
  for v in [0]+fullbasis+ basis:
   for j,e in enumerate(edges):values[system.alpha_var[e]]=bool(v>>j&1)
   assert not system.metric_tensor_numeric(values)
   if v in [0]+basis:assert system.alpha_star_preserving(values)
  entries.append({'q':q,'full_dimension':len(fullbasis),'full_supports':fullsupports,'dimension':len(basis),'form':form,'supports':supports})
 records.append({'n':n,'C':C,'graph6':g.graph6(),'branches':entries})
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(records,indent=2)+'\n')
for r in records:print(r['n'],r['C'],[(b['q'],b['dimension'],b['form']) for b in r['branches']])
