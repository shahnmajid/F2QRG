"""Checkpointed exact joint d,dstar,s counting, without curvature tests."""
import argparse,json,sys,time,subprocess,random,os
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from eulerian_core import CanonicalRoot,complete
from followup_core import full_dimension
from qlc_graph_counting import adjacency
VERSION='joint-d-s-v1'
def count(task):
 n,residue,parts=task;start=time.monotonic();canon=CanonicalRoot(n)
 h,dh,sh,joint=Counter(),Counter(),Counter(),Counter();parents=both=sf=ss=0
 p=subprocess.Popen([str(ROOT/'nauty/geng'),'-q',str(n-1),f'{residue}/{parts}'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
 try:
  for code in p.stdout:
   parents+=1;N=complete(adjacency(code,n-1))
   if N is None or not canon.accepts(N):continue
   d,ds=full_dimension(N,True);h[d-ds]+=1;dh[d]+=1;sh[ds]+=1;joint[f'{d},{ds}']+=1
   if all((N[x]&N[y]).bit_count()%2==0 for x in range(n) for y in range(x+1,n)):
    both+=1;sf+=1<<d;ss+=1<<ds
  if p.wait():raise RuntimeError('geng failed')
 finally:
  if p.poll() is None:p.terminate();p.wait()
 return dict(version=VERSION,n=n,residue=residue,parts=parts,parents=parents,histogram_s=dict(h),histogram_d=dict(dh),histogram_dstar=dict(sh),joint=dict(joint),both_graphs=both,sigma1_QLCs_on_eulerian=sf,star_sigma1_on_eulerian=ss,worker_seconds=time.monotonic()-start)
def save(path,obj):
 temp=path.with_suffix('.tmp');temp.write_text(json.dumps(obj,sort_keys=True)+'\n');os.replace(temp,path)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=12);ap.add_argument('--parts',type=int,default=4096);ap.add_argument('--workers',type=int,default=8);ap.add_argument('--limit',type=int,default=0)
 args=ap.parse_args();folder=Path(__file__).with_name(f's-counts{args.n}-checkpoints');folder.mkdir(exist_ok=True)
 done={int(p.stem) for p in folder.glob('*.json')};todo=[i for i in range(args.parts) if i not in done];random.Random(20261129).shuffle(todo)
 if args.limit:todo=todo[:args.limit]
 start=time.monotonic();cpu=0
 with ProcessPoolExecutor(max_workers=args.workers) as pool:
  for i,f in enumerate(as_completed([pool.submit(count,(args.n,j,args.parts)) for j in todo]),1):
   row=f.result();save(folder/f'{row["residue"]:04}.json',row);cpu+=row['worker_seconds']
   if i%8==0:print(json.dumps(dict(completed=len(done)+i,parts=args.parts,session_seconds=round(time.monotonic()-start,1),worker_seconds=round(cpu,1))),flush=True)
 totals=Counter();hist={name:Counter() for name in ('histogram_s','histogram_d','histogram_dstar','joint')}
 for p in folder.glob('*.json'):
  r=json.loads(p.read_text());assert r['version']==VERSION and r['n']==args.n and r['parts']==args.parts
  for name in hist:hist[name].update(r[name])
  for name in ('parents','both_graphs','sigma1_QLCs_on_eulerian','star_sigma1_on_eulerian','worker_seconds'):totals[name]+=r[name]
 rows=len(list(folder.glob('*.json')));N=sum(hist['histogram_s'].values())
 result=dict(n=args.n,complete=rows==args.parts,completed_parts=rows,parts=args.parts,eulerian_graphs=N,**totals,**{k:dict(v) for k,v in hist.items()})
 result['sigma0_QLCs']=sum((1<<int(k))*v for k,v in hist['histogram_d'].items());result['star_sigma0_QLCs']=sum((1<<int(k))*v for k,v in hist['histogram_dstar'].items())
 result['mean_s']=sum(int(k)*v for k,v in hist['histogram_s'].items())/N if N else None
 if result['complete']:
  ref=json.loads((ROOT/f'data/qlc-eulerian-counts{args.n}-user-result.json').read_text())['rows'][0]
  assert dict(hist['histogram_dstar'])==ref['histogram']
  for k in ('parents','eulerian_graphs','both_graphs','star_sigma0_QLCs','star_sigma1_on_eulerian'):assert result[k]==ref[k],k
  assert sum(hist['histogram_d'].values())==sum(hist['histogram_dstar'].values())==N
  assert sum(int(k)*v for k,v in hist['histogram_s'].items())==sum(int(k)*v for k,v in hist['histogram_d'].items())-sum(int(k)*v for k,v in hist['histogram_dstar'].items())
 save(Path(__file__).with_name(f's-counts{args.n}.json'),result)
 print(json.dumps({k:v for k,v in result.items() if k not in hist},indent=2),flush=True)
if __name__=='__main__':main()
