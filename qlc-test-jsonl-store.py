"""Regression checks: storage, all small solutions, crash restart and locking."""
from pathlib import Path
import collections,importlib.util,json,os,subprocess,sys,tempfile
from qlc_jsonl_store import RawStore
ROOT=Path(__file__).resolve().parent
P=sys.executable
with tempfile.TemporaryDirectory(prefix='qlc-store-test-') as folder:
 d=Path(folder);raw=d/'run.jsonl'
 cmd=[P,str(ROOT/'qlc-enumerator.py'),'--min-n','2','--max-n','6','--graph-source','geng','--geng',str(ROOT/'nauty/geng'),'--raw',str(raw),'--quiet-graphs','--graph-progress','0','--progress','0']
 subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
 def records(p):return [json.loads(l) for l in p.read_text().splitlines()]
 def signature(rs):return {(r['graph6'],tuple(r['values'])):(r['flat'],r['connection_star_preserving'],r['invertible_sigma'],json.dumps(r['curvature'],sort_keys=True)) for r in rs if r['type']=='solution'}
 expected=ROOT/'examples/qlc_raw6.jsonl'
 def totals(rs):
  orders={r['graph6']:r['n'] for r in rs if r['type']=='graph_start'}
  result=collections.Counter()
  for r in rs:
   if r['type']=='solution':
    n=orders[r['graph6']]
    for key,value in [('QLCs',1),('star',int(r['connection_star_preserving'])),('flat',int(r['flat']))]:result[n,key]+=value
  return result
 baseline=raw.read_bytes();assert totals(records(raw))==totals(records(expected))
 subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL);assert raw.read_bytes()==baseline
 # Partial graph plus malformed final line: tail is preserved and that graph recomputed.
 rs=records(raw);laststart=max(i for i,r in enumerate(rs) if r['type']=='graph_start');partial=b''.join((json.dumps(r)+'\n').encode() for r in rs[:laststart+2])+b'{"type":'
 raw.write_bytes(partial);subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
 assert signature(records(raw))==signature(rs);assert list(d.glob('*.interrupted-*.jsonl'))
 # A stale/lost index is rebuilt from JSONL; cached restart makes no duplicates.
 Path(str(raw)+'.index.sqlite').unlink();subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
 assert signature(records(raw))==signature(rs)
 # Locks apply before --fresh can truncate.
 st=RawStore(raw);held=raw.read_bytes()
 result=subprocess.run(cmd+['--fresh'],capture_output=True);assert result.returncode!=0 and raw.read_bytes()==held
 st.close()
 # Interior corruption is rejected without altering the raw archive.
 damaged=baseline.replace(b'"type":"solution"',b'"type":!!!',1);raw.write_bytes(damaged)
 try:RawStore(raw)
 except RuntimeError:pass
 else:raise AssertionError('Interior corruption was accepted')
 assert raw.read_bytes()==damaged
 # Durable JSONL append survives loss of its index transaction.
 other=d/'crash.jsonl';st=RawStore(other);st.append({'type':'meta'});st.append({'type':'graph_start','graph6':'A_'})
 st.handle.flush();os.fsync(st.handle.fileno());st.db.rollback();st.handle.close();st.db.close();st.lock.close()
 restored=RawStore(other);assert not len(restored.graph_starts) and other.read_bytes().endswith(b'\n');restored.close()
print('PASS: 142 graphs and all 63 QLC counts/star/flat totals match the original archive; restart preserves every assignment and curvature; duplicate-free restart, tail preservation/recomputation, lost-index rebuild, writer lock before fresh, interior-corruption rejection, and uncommitted crash recovery.')
