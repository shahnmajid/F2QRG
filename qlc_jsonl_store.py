"""Bounded-memory, graph-atomic JSONL storage for the F2 enumerator.
SQLite is a disposable index; JSONL is the authoritative archive. An unfinished
last graph is preserved in a side file and recomputed on restart. Corruption
before the final physical line is rejected without modifying the archive.
"""
from collections.abc import Mapping
from pathlib import Path
import fcntl,json,os,shutil,sqlite3,time

class Records(Mapping):
 def __init__(self,store,table):self.store,self.table=store,table
 def __len__(self):return self.store.db.execute(f'SELECT count(*) FROM {self.table}').fetchone()[0]
 def __iter__(self):
  for (g,) in self.store.db.execute(f'SELECT graph6 FROM {self.table}'):yield g
 def __contains__(self,g):return self.store.db.execute(f'SELECT 1 FROM {self.table} WHERE graph6=?',(g,)).fetchone() is not None
 def __getitem__(self,g):
  row=self.store.db.execute(f'SELECT offset,length FROM {self.table} WHERE graph6=?',(g,)).fetchone()
  if row is None:raise KeyError(g)
  return self.store.read(*row)
class Solutions:
 def __init__(self,store):self.store=store
 def get(self,g,default=None):
  # Main solver needs len() and repeated iteration, bounded to one graph.
  return [self.store.read(o,l) for o,l in self.store.db.execute('SELECT offset,length FROM solutions WHERE graph6=? ORDER BY offset',(g,))]
class RawStore:
 def __init__(self,filename,fsync_records=False,fresh=False):
  self.filename=str(Path(filename).resolve());self.fsync_records=fsync_records
  self.lock=open(self.filename+'.lock','a+b')
  try:fcntl.flock(self.lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError:
   self.lock.close();raise RuntimeError('Another writer is using this JSONL archive.')
  try:
   self.handle=open(self.filename,'w+b' if fresh else 'a+b');self.db=sqlite3.connect(self.filename+'.index.sqlite')
   self.db.execute('PRAGMA cache_size=-4096')
   self.db.executescript('''CREATE TABLE IF NOT EXISTS info(key TEXT PRIMARY KEY,value TEXT);
CREATE TABLE IF NOT EXISTS starts(graph6 TEXT PRIMARY KEY,offset INTEGER,length INTEGER);
CREATE TABLE IF NOT EXISTS solutions(graph6 TEXT,offset INTEGER PRIMARY KEY,length INTEGER);
CREATE INDEX IF NOT EXISTS solution_graph ON solutions(graph6);
CREATE TABLE IF NOT EXISTS completed(graph6 TEXT PRIMARY KEY,offset INTEGER,length INTEGER);
CREATE TABLE IF NOT EXISTS meta(offset INTEGER PRIMARY KEY,length INTEGER);''')
   info=dict(self.db.execute('SELECT key,value FROM info'));st=os.fstat(self.handle.fileno())
   if fresh or info.get('size')!=str(st.st_size) or info.get('mtime')!=str(st.st_mtime_ns):self.rebuild()
   else:
    self.lastgood=int(info['lastgood']);self.trim_tail()
   self.graph_starts=Records(self,'starts');self.completed=Records(self,'completed');self.solutions=Solutions(self)
   self.meta_records=[self.read(o,l) for o,l in self.db.execute('SELECT offset,length FROM meta ORDER BY offset')]
  except BaseException:
   if hasattr(self,'db'):self.db.close()
   if hasattr(self,'handle'):self.handle.close()
   self.lock.close();raise
 def read(self,o,l):
  self.handle.seek(o);return json.loads(self.handle.read(l))
 def index(self,r,o,l):
  kind=r['type'];g=r.get('graph6')
  if kind in ('graph_start','graph_complete'):
   table='starts' if kind=='graph_start' else 'completed'
   self.db.execute(f'INSERT INTO {table} VALUES (?,?,?)',(g,o,l))
  elif kind=='solution':self.db.execute('INSERT INTO solutions VALUES (?,?,?)',(g,o,l))
  elif kind=='meta':self.db.execute('INSERT INTO meta VALUES (?,?)',(o,l))
  else:raise RuntimeError(f'Unknown JSONL record type {kind!r}')
 def rebuild(self):
  for table in ['starts','solutions','completed','meta','info']:self.db.execute(f'DELETE FROM {table}')
  self.handle.seek(0);size=os.fstat(self.handle.fileno()).st_size;self.lastgood=0;current=None;count=0;number=0
  while True:
   o=self.handle.tell();line=self.handle.readline()
   if not line:break
   try:r=json.loads(line)
   except (ValueError,UnicodeDecodeError):
    if self.handle.tell()!=size:raise RuntimeError(f'Malformed record inside archive at byte {o}; archive unchanged.')
    break
   kind=r.get('type');g=r.get('graph6')
   if kind=='meta':
    if current is not None:raise RuntimeError('Metadata inside an unfinished graph; archive unchanged.')
    if o==self.lastgood:self.lastgood=o+len(line)
   elif kind=='graph_start':
    if current is not None:raise RuntimeError('Noncontiguous unfinished graph records; archive unchanged.')
    current=g;count=0
   elif kind=='solution':
    if current!=g:raise RuntimeError('Solution outside its graph block; archive unchanged.')
    count+=1
   elif kind=='graph_complete':
    if current!=g or r.get('truncated') or count!=r['N_total']:raise RuntimeError('Invalid graph completion; archive unchanged.')
    current=None;self.lastgood=o+len(line)
   self.index(r,o,len(line));number+=1
   if number%10000==0:self.db.commit()
  self.trim_tail();self.checkpoint()
 def trim_tail(self):
  self.handle.seek(0,2);size=self.handle.tell()
  if size>self.lastgood:
   suffix=Path(self.filename+f'.interrupted-{time.time_ns()}.jsonl')
   self.handle.seek(self.lastgood)
   with suffix.open('xb') as out:shutil.copyfileobj(self.handle,out,1024*1024);out.flush();os.fsync(out.fileno())
   self.handle.truncate(self.lastgood);self.handle.flush();os.fsync(self.handle.fileno())
   for table in ['starts','solutions','completed','meta']:self.db.execute(f'DELETE FROM {table} WHERE offset>=?',(self.lastgood,))
   print(f'Preserved unfinished tail in {suffix.name}; restart will recompute that graph.',flush=True)
  # A final complete JSON object without a newline must be separated from future writes.
  if self.lastgood:
   self.handle.seek(self.lastgood-1)
   if self.handle.read(1)!=b'\n':
    self.handle.seek(0,2);self.handle.write(b'\n');self.lastgood+=1
  self.checkpoint()
 def checkpoint(self):
  self.handle.flush();st=os.fstat(self.handle.fileno())
  for k,v in [('size',st.st_size),('mtime',st.st_mtime_ns),('lastgood',self.lastgood)]:self.db.execute('INSERT OR REPLACE INTO info VALUES (?,?)',(k,str(v)))
  self.db.commit()
 def append(self,r):
  self.handle.seek(0,2);o=self.handle.tell();line=(json.dumps(r,sort_keys=True,separators=(',',':'))+'\n').encode()
  self.handle.write(line);self.handle.flush();self.index(r,o,len(line))
  if r['type'] in ('meta','graph_complete'):self.lastgood=o+len(line)
  if self.fsync_records or r['type']=='graph_complete':os.fsync(self.handle.fileno());self.checkpoint()
 def close(self):
  self.handle.flush();os.fsync(self.handle.fileno());self.checkpoint();self.handle.close();self.db.close();self.lock.close()
