"""Reproduce paper tables from the completed n<=9 archive prefix, streaming."""
import argparse,collections,csv,importlib.util,json,math,subprocess,sys
from pathlib import Path
spec=importlib.util.spec_from_file_location('qlc_enum',Path('qlc-enumerator.py'));m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--raw',default='qlc_raw9.jsonl')
p.add_argument('--max-n',type=int,default=9)
p.add_argument('--output-prefix',default='qlc-paper-statistics9')
p.add_argument('--labelg',default='nauty/labelg')
a=p.parse_args()
s=collections.defaultdict(collections.Counter);regular=[];current=None
with open(a.raw) as f:
 for line in f:
  r=json.loads(line);kind=r['type']
  if kind=='graph_start':
   if r['n']>a.max_n:break
   assert current is None
   current={'start':r,'counts':collections.Counter(),'braidings':set()}
  elif kind=='solution':
   current['braidings'].add(tuple(r['values'][:current['start']['lambda_variables']]));c=current['counts'];c['QLCs']+=1;c['star_QLCs']+=int(r['connection_star_preserving']);c['flat_QLCs']+=int(r['flat']);c['flat_star_QLCs']+=int(r['flat'] and r['connection_star_preserving'])
  elif kind=='graph_complete':
   assert current and not r['truncated'] and current['counts']['QLCs']==r['N_total']
   start=current['start'];n=start['n'];c=current['counts'];s[n]['graphs']+=1;s[n].update(c);s[n]['braidings']+=len(current['braidings'])
   s[n]['graphs_QLC']+=int(c['QLCs']>0);s[n]['graphs_star_QLC']+=int(c['star_QLCs']>0)
   if len(set(start['degree_sequence']))==1:regular.append((n,start['graph6'],c['QLCs']>0))
   current=None
assert current is None
candidates=[]
for n in range(2,a.max_n+1):
 pairs=[{i,(-i)%n} for i in range(1,n//2+1)]
 for mask in range(1,1<<len(pairs)):
  C=set().union(*(pairs[i] for i in range(len(pairs)) if mask>>i&1))
  if math.gcd(n,*C)!=1:continue
  g=m.Graph(n,tuple({tuple(sorted((x,(x+c)%n))) for x in range(n) for c in C}));candidates.append((n,g.graph6(),sorted(C)))
allcodes=[g for n,g,C in candidates]+[g for n,g,has in regular]
r=subprocess.run([a.labelg,'-q'],input='\n'.join(allcodes)+'\n',text=True,capture_output=True,check=True);labels=r.stdout.splitlines();assert len(labels)==len(allcodes)
cyclic={n:set() for n in range(2,a.max_n+1)}
for (n,g,C),label in zip(candidates,labels):cyclic[n].add(label)
for (n,g,has),label in zip(regular,labels[len(candidates):]):
 if label in cyclic[n]:s[n]['cyclic_graphs']+=1;s[n]['cyclic_graphs_QLC']+=int(has)
for n in s:
 assert s[n]['cyclic_graphs']==len(cyclic[n]);assert s[n]['graphs_QLC']==s[n]['graphs_star_QLC']
 s[n]['P_graph_QLC']=s[n]['graphs_QLC']/s[n]['graphs'];s[n]['P_graph_star_QLC']=s[n]['graphs_star_QLC']/s[n]['graphs'];s[n]['P_flat_given_star_QLC']=s[n]['flat_star_QLCs']/s[n]['star_QLCs']
rows=[dict(n=n,**s[n]) for n in sorted(s)];fields=['n']+list(s[2])
with open(a.output_prefix+'.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
Path(a.output_prefix+'.json').write_text(json.dumps({'source':f'completed n<={a.max_n} prefix of {a.raw}','sampling':'uniform connected graph isomorphism classes; QLCs are retained labelled assignments, not automorphism orbits','rows':rows},indent=2)+'\n')
print(json.dumps(rows,indent=2))
