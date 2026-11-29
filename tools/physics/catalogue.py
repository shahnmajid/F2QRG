"""Exact real Smith curvature catalogue, with label-invariant scalar moments."""
import argparse,json,subprocess,sys,time
from fractions import Fraction
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from compute import analyse
from qlc_graph_counting import adjacency

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,required=True);args=ap.parse_args();n=args.n
 start=time.monotonic();rows=[]
 p=subprocess.Popen([str(ROOT/'nauty/geng'),'-cq',str(n)],stdout=subprocess.PIPE)
 try:
  for code in p.stdout:
   N=adjacency(code,n)
   if any(v.bit_count()%2 for v in N):continue
   ns=[{y for y in range(n) if N[x]>>y&1} for x in range(n)]
   r=analyse(ns,f'n{n}-{len(rows)+1}',code.decode().strip())
   scal=list(map(Fraction,r['Scal_by_vertex']));mean=sum(scal)/n;second=sum(x*x for x in scal)/n
   r.update(mean_Scal=str(mean),mean_square_Scal=str(second),variance_within_graph=str(second-mean*mean))
   rows.append(r)
   if len(rows)%250==0:print(f'{len(rows)} graphs: {time.monotonic()-start:.1f}s',flush=True)
  assert p.wait()==0
 finally:
  if p.poll() is None:p.terminate();p.wait()
 refs=json.loads((ROOT/'data/eulerian-full-through11.json').read_text())['rows']
 expected=next(r['eulerian_graphs'] for r in refs if r['n']==n)
 assert len(rows)==expected
 out=Path(__file__).with_name(f'eulerian{n}-exact.json')
 out.write_text(json.dumps(dict(source='Exact dual real Lin-Lu-Yau curvature, independently checked by integer min-cost transport and reversed edges. Connected Eulerian graph isomorphism classes. Scalar moments use uniform counting measure on vertices.',complete=True,n=n,seconds=time.monotonic()-start,rows=rows),indent=2)+'\n')
 print(json.dumps(dict(graphs=len(rows),seconds=time.monotonic()-start,edges=sum(r['edges'] for r in rows),file=str(out))))
if __name__=='__main__':main()
