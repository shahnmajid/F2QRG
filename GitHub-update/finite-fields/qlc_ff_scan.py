#!/usr/bin/env python3
"""Bounded-memory metric scan with transactional SQLite checkpoints.

Only nonzero or incomplete metric cases retain individual families. Completed
zero cases are certified by their completed chunk. See README.md.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import fcntl
import itertools
import json
import multiprocessing
from pathlib import Path
import sqlite3
import time

from qlc_finite_fields import Field, Calculus, graphs, sigma_solutions, analyse_sigma
from directed_metric_reduction import metric_space, decode_directed_metric


COUNTS=('braidings','QLCs','star_QLCs','inner_QLCs','star_inner_QLCs',
        'metrics_with_QLCs','metrics_with_star_QLCs')
_cache={}


def metric_coordinates(calc, mode):
    return calc.edges if mode == 'symmetric' else calc.arrows


def square_metric_classes(calc):
    """Edge classes forced equal by opposite sides of every four-cycle.

    Necessary for every QLC with an edge-symmetric metric, without star
    or invertibility assumptions. See symmetric-square-reduction-20261215.txt.
    """
    if hasattr(calc,'_square_metric_classes'):
        return calc._square_metric_classes
    idx={edge:i for i,edge in enumerate(calc.edges)}
    parent=list(range(len(calc.edges)))
    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    def join(e,f):
        parent[find(idx[tuple(sorted(e))])]=find(idx[tuple(sorted(f))])
    for a,c in itertools.combinations(range(calc.n),2):
        common=set(calc.neighbors[a]) & set(calc.neighbors[c])
        for b,d in itertools.combinations(sorted(common),2):
            join((a,b),(c,d))
            join((a,d),(c,b))
    groups={}
    for i,edge in enumerate(calc.edges):
        groups.setdefault(find(i),[]).append(edge)
    result=sorted(groups.values(),key=lambda group:group[0])
    calc._square_metric_classes=result
    return result


def decode_metric(calc, metric_id, mode='directed', square_reduction=False):
    choices=[a for a in range(1,calc.f.q) if calc.f.bar[a]==a]
    if square_reduction and mode!='symmetric':
        raise ValueError('Square metric reduction requires edge-symmetric metrics')
    coords=square_metric_classes(calc) if square_reduction else metric_coordinates(calc,mode)
    values=[1]
    for _ in coords[1:]:
        metric_id,digit=divmod(metric_id,len(choices))
        values.append(choices[digit])
    if metric_id:
        raise ValueError('Metric ID outside the coordinate range')
    weights=({edge:value for group,value in zip(coords,values) for edge in group}
             if square_reduction else dict(zip(coords,values)))
    return {e:weights[tuple(sorted(e)) if mode=='symmetric' else e] for e in calc.arrows}


def calculate_chunk(job):
    cfg,graph_id,edges,start,stop=job
    key=(cfg['field'],cfg['n'],tuple(map(tuple,edges)))
    if key not in _cache:
        _cache.clear()
        _cache[key]=Calculus(cfg['n'],edges,Field(cfg['field']))
    calc=_cache[key]; field=calc.f
    choices=[a for a in range(1,field.q) if field.bar[a]==a]
    totals={k:0 for k in COUNTS}
    split={kind:{k:0 for k in COUNTS} for kind in ('edge_symmetric','genuinely_directed')}
    flat=flat_star=0
    complete=True; curvature_complete=cfg['curvature']
    retained=[]; begun=time.monotonic();valid_metrics=0
    for metric_id in range(start,stop):
        if cfg.get('metric_reduction')=='directed-square-linear-v1':
            metric=decode_directed_metric(calc,metric_id)
            if metric is None:continue
        else:
            metric=decode_metric(calc,metric_id,cfg.get('metrics','directed'),
                                 cfg.get('metric_reduction')=='opposite-square-edges-v1')
        valid_metrics+=1
        weights=[metric[e] for e in calc.arrows]
        began=time.monotonic(); families=[];method='unrestricted sigma enumeration'
        if calc.n>=5 and len(calc.edges)==calc.n*(calc.n-1)//2 and set(weights)=={1}:
            from complete_unit_classification import classify_complete
            known=classify_complete(calc.n,field.q)
            families=known['families'];status='complete';method=known['method']
            if cfg['curvature']:
                families=[analyse_sigma(calc,metric,f['lambda'],True,cfg['max_alpha']) for f in families]
        else:
            for values,status in sigma_solutions(calc,metric,cfg['timeout'],0):
                if values is not None:
                    families.append(analyse_sigma(calc,metric,values,cfg['curvature'],cfg['max_alpha']))
        okay=status=='complete'
        complete &= okay
        symmetric=all(metric[(x,y)]==metric[(y,x)] for x,y in calc.edges)
        counts={k:0 for k in COUNTS}
        counts['braidings']=counts['inner_QLCs']=len(families)
        counts['star_inner_QLCs']=sum(f['sigma_star_preserving'] for f in families)
        for k in ('QLCs','star_QLCs'):
            counts[k]=sum(f[k] for f in families)
        counts['metrics_with_QLCs']=int(counts['QLCs']>0)
        counts['metrics_with_star_QLCs']=int(counts['star_QLCs']>0)
        for k,v in counts.items():
            totals[k]+=v
            split['edge_symmetric' if symmetric else 'genuinely_directed'][k]+=v
        all_flat=cfg['curvature'] and all(f['curvature_complete'] for f in families)
        curvature_complete &= okay and all_flat
        if all_flat:
            flat+=sum(f['flat_QLCs'] for f in families)
            flat_star+=sum(f['flat_star_QLCs'] for f in families)
        if families or not okay:
            retained.append(dict(metric_id=metric_id,metric=weights,edge_symmetric=symmetric,
                                 complete=okay,status=status,seconds=time.monotonic()-began,
                                 counts=counts,families=families,method=method))
    return dict(graph_id=graph_id,start=start,stop=stop,complete=complete,
                curvature_complete=curvature_complete,seconds=time.monotonic()-begun,
                valid_normalised_metrics=valid_metrics,
                counts=totals,by_metric_symmetry=split,
                flat_QLCs=flat if curvature_complete else None,
                flat_star_QLCs=flat_star if curvature_complete else None,cases=retained)


def setup(path,config):
    db=sqlite3.connect(path)
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('PRAGMA synchronous=FULL')
    db.executescript('''
      CREATE TABLE IF NOT EXISTS metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
      CREATE TABLE IF NOT EXISTS graphs (id INTEGER PRIMARY KEY, description TEXT NOT NULL);
      CREATE TABLE IF NOT EXISTS chunks (
        graph_id INTEGER, start INTEGER, stop INTEGER, complete INTEGER,
        summary TEXT NOT NULL, PRIMARY KEY(graph_id,start));
      CREATE TABLE IF NOT EXISTS cases (
        graph_id INTEGER, metric_id INTEGER, description TEXT NOT NULL,
        PRIMARY KEY(graph_id,metric_id));
    ''')
    encoded=json.dumps(config,sort_keys=True)
    existing=db.execute("SELECT value FROM metadata WHERE key='configuration'").fetchone()
    if existing and existing[0]!=encoded:
        raise ValueError('Different mathematical configuration or batch size: choose a new output file')
    db.execute("INSERT OR REPLACE INTO metadata VALUES ('configuration',?)",(encoded,))
    db.commit()
    return db


def save_chunk(db,result):
    summary={k:v for k,v in result.items() if k!='cases'}
    with db:
        db.execute('DELETE FROM cases WHERE graph_id=? AND metric_id>=? AND metric_id<?',
                   (result['graph_id'],result['start'],result['stop']))
        db.executemany('INSERT INTO cases VALUES (?,?,?)',
                       [(result['graph_id'],r['metric_id'],json.dumps(r,separators=(',',':'))) for r in result['cases']])
        db.execute('INSERT OR REPLACE INTO chunks VALUES (?,?,?,?,?)',
                   (result['graph_id'],result['start'],result['stop'],int(result['complete']),json.dumps(summary)))


class Progress:
    """Rebuild from committed chunks on resume, then update after each commit."""
    def __init__(self, db, config, resume=False):
        self.config=config
        field=Field(config['field'])
        self.multiplier=sum(field.bar[a]==a for a in range(1,field.q))
        descriptions=[json.loads(r[0]) for r in db.execute('SELECT description FROM graphs')]
        self.expected=sum(g.get('normalised_candidates',g.get('normalised_metrics',0)) for g in descriptions)
        self.full=sum(g.get('full_normalised_metrics',0) for g in descriptions)
        self.tested=self.complete=self.valid=self.seconds=self.bad_curvature=0
        self.flat=self.flat_star=0
        self.counts=dict.fromkeys(COUNTS,0)
        self.split={key:dict.fromkeys(COUNTS,0) for key in ('edge_symmetric','genuinely_directed')}
        # Sparse 64 KiB pages, one byte per existing batch. 2 means retry.
        self.pages={}
        self.batch=config['batch_size']
        for i,(raw,) in enumerate(db.execute('SELECT summary FROM chunks'),1):
            row=json.loads(raw)
            self.add(row)
            if resume:
                page,slot=divmod(row['start']//self.batch,65536)
                key=(row['graph_id'],page)
                if key not in self.pages:self.pages[key]=bytearray(65536)
                self.pages[key][slot]=1 if row['complete'] else 2
                if i%500000==0:
                    print('Reading saved progress:',self.tested,'candidates',flush=True)

    def previous(self,graph_id,start):
        page,slot=divmod(start//self.batch,65536)
        entries=self.pages.get((graph_id,page))
        return entries[slot] if entries is not None else 0

    def add(self,r,sign=1):
        size=sign*(r['stop']-r['start'])
        self.tested+=size
        self.valid+=sign*r.get('valid_normalised_metrics',r['stop']-r['start'])
        if r['complete']:self.complete+=size
        self.seconds+=sign*r['seconds']
        scale=sign*self.multiplier
        for k,v in r['counts'].items():self.counts[k]+=scale*v
        for kind,d in self.split.items():
            for k,v in r['by_metric_symmetry'][kind].items():d[k]+=scale*v
        if r['curvature_complete']:
            self.flat+=scale*r['flat_QLCs']
            self.flat_star+=scale*r['flat_star_QLCs']
        else:self.bad_curvature+=sign

    def commit(self,db,row):
        old=None
        if self.previous(row['graph_id'],row['start'])==2:
            old=json.loads(db.execute('SELECT summary FROM chunks WHERE graph_id=? AND start=?',
                                      (row['graph_id'],row['start'])).fetchone()[0])
        save_chunk(db,row)
        if old is not None:self.add(old,-1)
        self.add(row)

    def snapshot(self,final=False):
        cfg=self.config
        complete=self.complete==self.expected
        curvature=bool(cfg['curvature'] and complete and not self.bad_curvature)
        result=dict(field=cfg['field'],n=cfg['n'],expected_normalised_metrics=self.expected,
                    tested_normalised_metrics=self.tested,complete_normalised_metrics=self.complete,
                    computation_seconds=self.seconds,valid_normalised_metrics=self.valid,
                    counts=self.counts.copy(),by_metric_symmetry={k:d.copy() for k,d in self.split.items()},
                    curvature_complete=curvature,flat_QLCs=self.flat if curvature else None,
                    flat_star_QLCs=self.flat_star if curvature else None,
                    scale_multiplier=self.multiplier,complete=complete,finished_process=final,
                    count_convention='counts include all common nonzero real scalings; graph automorphisms are not quotiented')
        if cfg.get('metric_reduction'):
            result.update(metric_reduction=cfg['metric_reduction'],full_normalised_metrics=self.full,
                          excluded_by_square_constraints=self.full-self.expected)
        if cfg.get('metric_reduction')=='directed-square-linear-v1':
            for prefix in ('expected','tested','complete'):
                result[prefix+'_normalised_candidates']=result.pop(prefix+'_normalised_metrics')
            result['excluded_by_square_constraints']=None
            if complete:
                result['expected_normalised_metrics']=self.valid
                result['excluded_by_square_constraints']=self.full-self.valid
        return result


def report(db,path,config,final=False,progress=None):
    result=(progress if progress is not None else Progress(db,config)).snapshot(final)
    temp=path.with_suffix('.summary.json.tmp')
    temp.write_text(json.dumps(result,indent=2)+'\n')
    temp.replace(path.with_suffix('.summary.json'))
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--resume-only',action='store_true',help='Refuse to create a new database')
    ap.add_argument('--field',type=int,required=True)
    ap.add_argument('--n',type=int,default=5)
    ap.add_argument('--metrics',choices=['directed','symmetric'],default='directed')
    ap.add_argument('--square-reduction',action='store_true',
                    help='Impose necessary four-cycle equations before solving: opposite-edge equalities for symmetric metrics, linear equations for directed metrics')
    ap.add_argument('--workers',type=int,default=2)
    ap.add_argument('--batch-size',type=int,default=64)
    ap.add_argument('--timeout',type=float,default=300)
    ap.add_argument('--curvature',action='store_true')
    ap.add_argument('--max-alpha',type=int,default=10000)
    ap.add_argument('--max-chunks',type=int,default=0,help='A deliberate partial trial; 0 unlimited')
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    if not 2<=args.n<=8 or args.workers<1 or args.batch_size<1 or min(args.timeout,args.max_alpha,args.max_chunks)<0:
        ap.error('Invalid range or limit')
    if args.n>6 and not args.square_reduction:
        ap.error('For n>6 use --square-reduction')
    field=Field(args.field)
    config=dict(version=1,field=args.field,n=args.n,batch_size=args.batch_size,
                curvature=args.curvature,metric_reality='real',normalise_scale=True,
                involution=field.description()['conjugation'])
    # Preserve the exact configuration of existing directed databases.
    if args.metrics!='directed':config['metrics']=args.metrics
    if args.square_reduction:config['metric_reduction']='opposite-square-edges-v1' if args.metrics=='symmetric' else 'directed-square-linear-v1'
    worker_config=dict(config,timeout=args.timeout,max_alpha=args.max_alpha)
    if args.resume_only:
        if not args.output.is_file():ap.error('Existing checkpoint not found: '+str(args.output))
        with sqlite3.connect(args.output.resolve().as_uri()+'?mode=ro',uri=True) as probe:
            saved=probe.execute("SELECT value FROM metadata WHERE key='configuration'").fetchone()
            if not saved or json.loads(saved[0])!=config:ap.error('Checkpoint configuration mismatch')
        probe.close()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    lock=args.output.with_suffix('.lock').open('a')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:ap.error('This database is already in use')
    db=setup(args.output,config)
    descriptions=[]
    weights=sum(field.bar[a]==a for a in range(1,field.q))
    for graph_id,edges in enumerate(graphs(args.n)):
        calc=Calculus(args.n,edges,field)
        desc=dict(n=args.n,edges=edges,arrows=calc.arrows,two_paths=calc.paths,alpha_edges=calc.alpha_edges,
                  normalised_metrics=weights**(len(metric_coordinates(calc,args.metrics))-1),nonzero_real_weights=[a for a in range(1,field.q) if field.bar[a]==a],
                  metric_id_encoding='First arrow has weight 1; remaining arrows are base-r digits, least significant first, indexing nonzero_real_weights')
        if args.metrics=='symmetric':
            desc['metric_coordinates']=calc.edges
            desc['metric_id_encoding']='First undirected edge has weight 1; remaining undirected edges are base-r digits, least significant first, indexing nonzero_real_weights; each weight applies to both arrows'
        if args.square_reduction and args.metrics=='symmetric':
            groups=square_metric_classes(calc)
            desc['full_normalised_metrics']=desc['normalised_metrics']
            desc['normalised_metrics']=weights**(len(groups)-1)
            desc['metric_classes']=groups
            desc['metric_id_encoding']='Opposite four-cycle edges share a weight. Classes are ordered by their least edge. First class has weight 1; remaining class weights use base-r digits, least significant first, indexing nonzero_real_weights.'
        if args.square_reduction and args.metrics=='directed':
            space=metric_space(calc)
            desc['full_normalised_metrics']=desc.pop('normalised_metrics')
            desc['normalised_candidates']=space['normalised_candidates']
            desc['directed_metric_space']=space
            desc['metric_id_encoding']='First arrow is 1. Other free arrow coordinates are nonzero fixed-field values, least significant first. Dependent coordinates follow the stored linear equations. IDs with a zero dependent coordinate are discarded.'
        encoded=json.dumps(desc)
        existing=db.execute('SELECT description FROM graphs WHERE id=?',(graph_id,)).fetchone()
        if existing and existing[0]!=encoded:
            raise ValueError('Graph catalogue or coordinate ordering changed; choose a new database')
        db.execute('INSERT OR IGNORE INTO graphs VALUES (?,?)',(graph_id,encoded))
        descriptions.append(desc)
    db.commit()
    print('Reading committed batches once before scheduling work...',flush=True)
    progress=Progress(db,config,resume=True)
    def jobs():
        count=0
        for graph_id,desc in enumerate(descriptions):
            total=desc.get('normalised_candidates',desc.get('normalised_metrics',0))
            for start in range(0,total,args.batch_size):
                if progress.previous(graph_id,start)==1:continue
                if args.max_chunks and count>=args.max_chunks:return
                count+=1
                yield (worker_config,graph_id,desc['edges'],start,min(total,start+args.batch_size))
    status=report(db,args.output,config,progress=progress)
    coverage='normalised_candidates' if config.get('metric_reduction')=='directed-square-linear-v1' else 'normalised_metrics'
    print('Expected '+coverage+':',status['expected_'+coverage],
          'already completed:',status['complete_'+coverage],flush=True)
    iterator=iter(jobs()); started=time.monotonic(); last_report=started
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=multiprocessing.get_context('spawn')) as pool:
        pending=set()
        def fill():
            while len(pending)<2*args.workers:
                job=next(iterator,None)
                if job is None:break
                pending.add(pool.submit(calculate_chunk,job))
        fill()
        while pending:
            finished,pending=wait(pending,timeout=5,return_when=FIRST_COMPLETED)
            for future in finished:progress.commit(db,future.result())
            fill()
            now=time.monotonic()
            if now-last_report>=30:
                status=report(db,args.output,config,progress=progress)
                print(json.dumps(dict(tested=status['tested_'+coverage],complete=status['complete_'+coverage],
                                      total=status['expected_'+coverage],seconds=round(now-started),QLCs=status['counts']['QLCs'])),flush=True)
                last_report=now
    print('Checking final totals against all saved batches...',flush=True)
    checked=Progress(db,config).snapshot(True)
    running=progress.snapshot(True)
    if any(checked[k]!=running[k] for k in checked if k!='computation_seconds'):
        raise RuntimeError('Progress mismatch: saved batches are intact. Check before using totals.')
    status=report(db,args.output,config,final=True,progress=progress)
    with db:
        db.execute('INSERT OR REPLACE INTO metadata VALUES (?,?)',('last_session_seconds',str(time.monotonic()-started)))
    db.execute('PRAGMA wal_checkpoint(TRUNCATE)')
    db.close()
    print(json.dumps(status,indent=2),flush=True)


if __name__=='__main__':
    main()
