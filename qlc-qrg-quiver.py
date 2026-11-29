#!/usr/bin/env python3
"""Build the complete labelled QRG morphism quiver through six vertices.

Geometric arrows W->V are vertex maps psi; their form pullbacks go V->W.
The original raw archive and enumerator are read-only.
"""
import argparse,collections,hashlib,importlib.util,itertools,json,random,sys,time
from pathlib import Path

ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('qlc_original',ROOT/'qlc-enumerator.py')
m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)

def xorall(values):
 out=0
 for value in values:out^=value
 return out

def nullspace(rows,n):
 piv={}
 for row in rows:
  while row:
   i=row.bit_length()-1
   if i not in piv:piv[i]=row;break
   row^=piv[i]
 free=[i for i in range(n) if i not in piv];basis=[]
 for f in free:
  v=1<<f
  for i,row in sorted(piv.items()):
   if (row&v).bit_count()%2:v|=1<<i
  assert all((row&v).bit_count()%2==0 for row in rows)
  basis.append(v)
 return free,basis

def star_alpha_basis(graph,q):
 N=[set(graph.neighbors(x)) for x in range(graph.n)]
 edges=[e for e in graph.directed_edges() if N[e[0]]&N[e[1]]];idx={e:i for i,e in enumerate(edges)};rows=[]
 for x in range(graph.n):
  for u in N[x]:
   for w in N[x]&N[u]:
    row=(1<<idx[x,w])^(1<<idx[u,x])
    if q:
     for y in N[x]&N[w]:row^=1<<idx[y,x]
    rows.append(row)
 rows += [(1<<idx[x,y])^(1<<idx[y,x]) for x,y in edges if x<y]
 free,basis=nullspace(rows,len(edges))
 return edges,free,basis

class Geo:
 def __init__(self,start):
  self.start=start;self.graph=m.Graph(start['n'],tuple(tuple(e) for e in start['edges']));self.g6=start['graph6'];self.n=self.graph.n
  self.N=[set(self.graph.neighbors(x)) for x in range(self.n)]
  self.edges=self.graph.directed_edges();self.paths=self.graph.all_two_paths();self.path_index={p:i for i,p in enumerate(self.paths)}
  self.blocks=collections.defaultdict(list)
  for p in self.paths:self.blocks[p[0],p[2]].append(p)
  self.blockbits={end:xorall(1<<self.path_index[p] for p in ps) for end,ps in self.blocks.items()}
  self.system=m.QLCSystem(self.graph)
  self.nodes=[]
 def bits(self,paths):return xorall(1<<self.path_index[p] for p in paths)

class Node:
 def __init__(self,geo,record,nodeid,cluster):
  self.geo=geo;self.record=record;self.id=nodeid;self.cluster=cluster;self.values=record['values']
  sysg=geo.system
  self.q=self.values[next(iter(sysg.lambda_var.values()))]^(next(iter(sysg.lambda_var))[0]==next(iter(sysg.lambda_var))[2])
  assert all(self.values[i]==(self.q^(x==z)) for (x,y,z),i in sysg.lambda_var.items())
  self.sigma={p:geo.bits(sysg.sigma_numeric(p,self.values)) for p in geo.paths}
  self.alpha={e:geo.bits(sysg.alpha_numeric(e,self.values)) for e in geo.edges}
  self.nabla={e:geo.bits(sysg.connection_numeric(e,self.values)) for e in geo.edges}
  assert not sysg.metric_tensor_numeric(self.values)
  assert sysg.sigma_star_preserving(self.values) and sysg.alpha_star_preserving(self.values)
  assert sysg.invertible_by_rank(self.values)
  self.alpha_coords={e:self.values[i] for e,i in sysg.alpha_var.items()}

def metric_maps(W,V):
 # Complete backtracking enumeration of locally injective graph homomorphisms.
 if any(len(W.N[x])>max(map(len,V.N)) for x in range(W.n)):return
 square=[set(W.N[x])|set().union(*(W.N[y] for y in W.N[x]))-{x} for x in range(W.n)]
 order=sorted(range(W.n),key=lambda x:(-len(W.N[x]),-len(square[x]),x))
 assigned=[-1]*W.n
 def visit(level):
  if level==W.n:yield tuple(assigned);return
  x=order[level]
  for v in range(V.n):
   if len(W.N[x])>len(V.N[v]):continue
   if any(assigned[y]==v for y in square[x] if assigned[y]>=0):continue
   if any(assigned[y] not in V.N[v] for y in W.N[x] if assigned[y]>=0):continue
   assigned[x]=v;yield from visit(level+1);assigned[x]=-1
 yield from visit(0)

def sigma_fast(W,V,psi,qW,qV):
 if qW!=qV:return False
 if qW==0:return all(len(W.N[x])==len(V.N[psi[x]]) for x in range(W.n))
 for x in range(W.n):
  for z in range(x+1,W.n):
   common=W.N[x]&W.N[z]
   if common and {psi[y] for y in common}!=V.N[psi[x]]&V.N[psi[z]]:return False
 return True

def pull_tables(W,V,psi):
 edges=collections.defaultdict(list);paths=collections.defaultdict(lambda:0)
 for e in W.edges:edges[tuple(psi[x] for x in e)].append(e)
 for p in W.paths:paths[tuple(psi[x] for x in p)]^=1<<W.path_index[p]
 return edges,paths

def pullbits(bits,V,paths):
 out=0
 while bits:
  bit=bits&-bits;i=bit.bit_length()-1;out^=paths[V.paths[i]];bits^=bit
 return out

def intertwines(dataW,dataV,W,V,edges,paths):
 return all(xorall(dataW[e] for e in edges[eV])==pullbits(dataV[eV],V,paths) for eV in V.edges)

def sigma_direct(A,B,paths):
 W,V=A.geo,B.geo
 for pV in V.paths:
  pulled=paths[pV];left=0
  while pulled:
   bit=pulled&-pulled;left^=A.sigma[W.paths[bit.bit_length()-1]];pulled^=bit
  if left!=pullbits(B.sigma[pV],V,paths):return False
 return True

def metric_direct(W,V,psi):
 # Independent tensor coefficient criterion, including all non-return paths.
 for x,y,z in W.paths:
  pulled=int(psi[x]==psi[z] and psi[x]!=psi[y] and psi[y] in V.N[psi[x]])
  if pulled!=int(x==z):return False
 return True

def load(raw):
 starts={};solutions=collections.defaultdict(list);completed={};retain=False
 for lineno,line in enumerate(raw.open(),1):
  if not line.strip():continue
  r=json.loads(line)
  if r['type']=='graph_start':retain=2<=r['n']<=6
  if not retain:continue
  if r['type']=='graph_start':starts[r['graph6']]=r
  elif r['type']=='solution':solutions[r['graph6']].append(r)
  elif r['type']=='graph_complete':completed[r['graph6']]=r
 assert set(starts)==set(completed)
 for g,r in completed.items():
  assert not r['truncated'] and r['N_total']==len(solutions[g])
 geos=[];nodes=[];clusters=[]
 for g,start in starts.items():
  star=[r for r in solutions[g] if r['connection_star_preserving'] and 2<=start['n']<=6]
  if not star:continue
  geo=Geo(start);geos.append(geo)
  for record in solutions[g]:
   assert not geo.system.metric_tensor_numeric(record['values'])
   actual=geo.system.sigma_star_preserving(record['values']) and geo.system.alpha_star_preserving(record['values'])
   assert actual==record['connection_star_preserving']
  groups=collections.defaultdict(list)
  for r in star:groups[tuple(r['values'][:start['lambda_variables']])].append(r)
  for L,records in groups.items():
   cid=f'C{len(clusters)+1:02d}';cluster={'id':cid,'graph6':g,'n':geo.n,'name':start['name'],'edges':start['edges'],'nodes':[]}
   for r in sorted(records,key=lambda r:r['solution_number']):
    node=Node(geo,r,f'Q{len(nodes)+1:02d}',cid);geo.nodes.append(node);nodes.append(node);cluster['nodes'].append(node.id)
   q=nodes[-1].q;cluster['q']=q
   alphaedges,free,basis=star_alpha_basis(geo.graph,q)
   cluster['alpha_dimension']=len(basis);cluster['alpha_variable_edges']=[list(e) for e in alphaedges]
   cluster['alpha_basis']=[[list(e) for i,e in enumerate(alphaedges) if v&(1<<i)] for v in basis]
   assert len(records)==2**len(basis)
   coords=set()
   for node in geo.nodes:
    if node.cluster!=cid:continue
    vector=xorall(node.alpha_coords.get(e,0)<<i for i,e in enumerate(alphaedges));param=tuple((vector>>i)&1 for i in free)
    assert vector==xorall(v for v,b in zip(basis,param) if b)
    node.parameters=param;coords.add(param)
   assert len(coords)==len(records)
   clusters.append(cluster)
 return geos,nodes,clusters

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--raw',type=Path,default=ROOT/'examples/qlc_raw6.jsonl')
 p.add_argument('--out',type=Path,default=Path('qlc-qrg-quiver6.json'))
 p.add_argument('--type',choices=('both','eulerian','co-eulerian'),default='both',help='retain sigma_0, sigma_1, or both')
 args=p.parse_args()
 if args.raw.resolve()==args.out.resolve():p.error('output must differ from input')
 raw=args.raw;geos,nodes,clusters=load(raw);edges=[];metric_count=0;sigma_count=0;direct_checks=0
 if args.type!='both':
  qtype={'eulerian':0,'co-eulerian':1}[args.type]
  nodes=[node for node in nodes if node.q==qtype]
  clusters=[c for c in clusters if c['q']==qtype]
  for geo in geos:geo.nodes=[node for node in geo.nodes if node.q==qtype]
  geos=[geo for geo in geos if geo.nodes]
 started=time.time();connection_checks=0
 # Exhaustive cross-check of the backtracking generator on smaller domains.
 brute_pairs=0
 for W in geos:
  for V in geos:
   if (W.n<=4 and V.n<=4) or V.n<=3:
    actual=set(metric_maps(W,V))
    expected={psi for psi in itertools.product(range(V.n),repeat=W.n) if all(psi[y] in V.N[psi[x]] for x,y in W.edges) and metric_direct(W,V,psi)}
    assert actual==expected,(W.g6,V.g6);brute_pairs+=1
 for W in geos:
  for V in geos:
   for psi in metric_maps(W,V):
    metric_count+=1;assert metric_direct(W,V,psi)
    lifts,paths=pull_tables(W,V,psi)
    sigcache={}
    for A in W.nodes:
     for B in V.nodes:
      key=A.q,B.q
      if key not in sigcache:
       fast=sigma_fast(W,V,psi,*key);direct=sigma_direct(A,B,paths);assert fast==direct,(W.g6,V.g6,psi,key)
       sigcache[key]=fast;direct_checks+=1
      connectionok=intertwines(A.nabla,B.nabla,W,V,lifts,paths);connection_checks+=1
      if not sigcache[key]:
       assert not connectionok,(A.id,B.id,psi,'connection without sigma');continue
      sigma_count+=1
      alphaok=intertwines(A.alpha,B.alpha,W,V,lifts,paths)
      assert alphaok==connectionok,(A.id,B.id,psi)
      if alphaok:
       assert B.record['flat'] is False or A.record['flat'] is True
       edges.append({'source':A.id,'target':B.id,'psi':list(psi)})
  print(f'Completed source graph n={W.n}, {W.g6}; arrows={len(edges)}',flush=True)
 lookup={(e['source'],e['target'],tuple(e['psi'])) for e in edges}
 for e in edges:
  psi=e['psi'];iso=False
  if len(psi)==len(set(psi))==next(node.geo.n for node in nodes if node.id==e['target']):
   inverse=[0]*len(psi)
   for i,j in enumerate(psi):inverse[j]=i
   iso=(e['target'],e['source'],tuple(inverse)) in lookup
  e['isomorphism']=iso;e['identity']=e['source']==e['target'] and psi==list(range(len(psi)))
 assert sum(e['identity'] for e in edges)==len(nodes)
 bysource=collections.defaultdict(list)
 for e in edges:bysource[e['source']].append(e)
 rng=random.Random(20261004);composition_checks=0
 for _ in range(2000 if edges else 0):
  f=rng.choice(edges);gs=bysource[f['target']]
  g=rng.choice(gs);composite=tuple(g['psi'][v] for v in f['psi'])
  assert (f['source'],g['target'],composite) in lookup;composition_checks+=1
 parent={n.id:n.id for n in nodes}
 def find(x):
  while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
  return x
 for e in edges:
  if e['isomorphism']:parent[find(e['source'])]=find(e['target'])
 iso_classes=len({find(n.id) for n in nodes})
 node_records=[]
 for node in nodes:
  node_records.append({'id':node.id,'cluster':node.cluster,'graph6':node.geo.g6,'n':node.geo.n,'name':node.geo.start['name'],'solution_number':node.record['solution_number'],'q':node.q,'alpha_parameters':list(node.parameters),'alpha_true_edges':[list(e) for e,v in node.alpha_coords.items() if v],'flat':node.record['flat'],'values':node.values})
 clusterpairs=collections.Counter((next(n.cluster for n in nodes if n.id==e['source']),next(n.cluster for n in nodes if n.id==e['target'])) for e in edges if not e['isomorphism'])
 summary={'graph_count':len(geos),'qrg_isomorphism_classes':iso_classes,'nodes':len(nodes),'clusters':len(clusters),'arrows':len(edges),'identities':sum(e['identity'] for e in edges),'isomorphisms':sum(e['isomorphism'] for e in edges),'nonisomorphisms':sum(not e['isomorphism'] for e in edges),'metric_vertex_maps':metric_count,'sigma_candidate_node_maps':sigma_count,'independent_sigma_checks':direct_checks,'composition_checks':composition_checks,'direct_connection_checks':connection_checks,'brute_force_metric_map_pairs':brute_pairs,'elapsed_seconds':time.time()-started}
 result={'format':'qrg-quiver-v1','field':'F_2','calculus':'Omega_min','metric':'unique over F_2','selection':args.type,'source_file':str(args.raw),'source_sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),'orientation':'geometric W -> V; form pullback Omega(V) -> Omega(W)','nodes_are':'all retained star-preserving solutions on chosen graph representatives; not quotiented by QRG isomorphism','includes':'all vertex maps, identities and parallel arrows','summary':summary,'nodes':node_records,'clusters':clusters,'arrows':edges,'nonisomorphism_cluster_bundles':[{'source':a,'target':b,'count':count} for (a,b),count in sorted(clusterpairs.items())]}
 args.out.parent.mkdir(parents=True,exist_ok=True)
 args.out.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(summary,indent=2));print(json.dumps(result['nonisomorphism_cluster_bundles'],indent=2))
if __name__=='__main__':main()
