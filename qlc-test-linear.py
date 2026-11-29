"""Compare independent SAT and classification enumeration on completed fixtures."""
import json
from pathlib import Path

def load(name):
 records=[json.loads(l) for l in Path(name).read_text().splitlines()]
 solutions={(r['graph6'],tuple(r['values'])):{k:v for k,v in r.items() if k not in ('solution_number',)} for r in records if r['type']=='solution'}
 graphs={r['graph6']:r['N_total'] for r in records if r['type']=='graph_complete'}
 seconds=sum(r['elapsed_seconds'] for r in records if r['type']=='graph_complete')
 return solutions,graphs,seconds
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('linear');p.add_argument('sat');a=p.parse_args()
 L,LG,lt=load(a.linear);S,SG,st=load(a.sat)
 assert L==S and LG==SG
 print(f'PASS {len(LG)} graphs, {len(L)} full solutions including curvature and star flags; solving/analysis time linear {lt:.3f}s, SAT {st:.3f}s')
