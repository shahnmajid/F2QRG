#!/usr/bin/env python3
"""Count connected Eulerian graphs with star, full/flat, or combined statistics.

Modes: star computes d*(G); full computes d(G) and flatness; all computes both
in one graph traversal. At odd order all QLC-bearing graphs are covered.
At even order non-Eulerian co-Eulerian graphs require qlc-graph-counts.py.
Repeat an unchanged command to resume completed SQLite partitions.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import csv, fcntl, hashlib, io, json, multiprocessing, os, shutil, signal, sqlite3, subprocess, time
from pathlib import Path
from qlc_graph_counting import adjacency, flat_sigma1
from eulerian_core import CanonicalRoot, complete, star_dimension, graph6, library_path
from followup_core import full_dimension

ALGORITHM = 'eulerian-modes-v1'
STOP = None
ROOT = Path(__file__).resolve().parent

def fields(mode):
    keys = ['parents','eulerian_graphs','both_graphs']
    if mode in ('star','all'):
        keys += ['star_sigma0_QLCs','positive_excess','star_sigma1_on_eulerian']
        keys += [f'dstar_{k}' for k in range(71)]
    if mode in ('full','all'):
        keys += ['sigma0_QLCs','positive_excess_d','sigma1_QLCs_on_eulerian',
                 'flat_sigma0_QLCs','flat_sigma1_QLCs_on_eulerian',
                 'flat_QLCs_on_eulerian','flat_star_QLCs_on_eulerian']
        keys += [f'd_{k}' for k in range(71)]
    return keys

def initialise_worker(stop):
    global STOP
    STOP = stop
    signal.signal(signal.SIGINT, signal.SIG_IGN)

def count_partition(task):
    n,residue,modulus,geng,mode = task
    totals = dict.fromkeys(fields(mode),0)
    started = time.monotonic()
    canonical = CanonicalRoot(n)
    examples_d = {}; examples_dstar = {}; flat_graphs = []; co_graphs = []
    command = [geng,'-q',str(n-1)]  # Disconnected parents must be included.
    if modulus > 1: command.append(f'{residue}/{modulus}')
    process = subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    try:
        for code in process.stdout:
            if totals['parents'] % 4096 == 0 and STOP.is_set(): return None
            totals['parents'] += 1
            N = complete(adjacency(code,n-1))
            if N is None or not canonical.accepts(N): continue
            totals['eulerian_graphs'] += 1
            co = all(not ((N[x]&N[y]).bit_count()&1)
                     for x in range(n) for y in range(x+1,n))
            totals['both_graphs'] += int(co)
            if mode == 'all': d,ds = full_dimension(N,with_star=True)
            elif mode == 'full': d = full_dimension(N)
            else: ds = star_dimension(N)
            if mode in ('star','all'):
                totals[f'dstar_{ds}'] += 1
                totals['star_sigma0_QLCs'] += 1<<ds
                totals['positive_excess'] += max(0,(1<<ds)-2)
                if co: totals['star_sigma1_on_eulerian'] += 1<<ds
                if ds != 1: examples_dstar.setdefault(str(ds),graph6(N))
            if mode in ('full','all'):
                totals[f'd_{d}'] += 1
                totals['sigma0_QLCs'] += 1<<d
                totals['positive_excess_d'] += max(0,(1<<d)-2)
                if d != 1: examples_d.setdefault(str(d),graph6(N))
                cycle = all(row.bit_count()==2 for row in N)
                flat1 = co and flat_sigma1(N)
                totals['flat_sigma0_QLCs'] += int(cycle)
                totals['flat_sigma1_QLCs_on_eulerian'] += int(flat1)
                totals['flat_star_QLCs_on_eulerian'] += int(cycle)+int(flat1)
                totals['flat_QLCs_on_eulerian'] += int(cycle)+int(flat1)+(2 if cycle and n==3 else 0)
                if cycle: flat_graphs.append(dict(graph6=graph6(N),q=0,inner=True))
                if flat1: flat_graphs.append(dict(graph6=graph6(N),q=1,inner=True))
                if co:
                    totals['sigma1_QLCs_on_eulerian'] += 1<<d
                    record=dict(graph6=graph6(N),d=d,flat_inner=bool(flat1))
                    if mode=='all': record['dstar']=ds
                    co_graphs.append(record)
        error=process.stderr.read().decode(errors='replace')
        if process.wait(): raise RuntimeError(f'geng failed: {error}')
        if STOP.is_set(): return None
    finally:
        if process.poll() is None: process.terminate(); process.wait()
    result=dict(n=n,residue=residue,modulus=modulus,worker_seconds=time.monotonic()-started,**totals)
    if mode in ('star','all'): result['examples_dstar']=examples_dstar
    if mode in ('full','all'):
        result.update(examples_d=examples_d,flat_graphs=flat_graphs,co_eulerian_graphs=co_graphs)
    return result

def atomic_write(path, content):
    temporary = Path(str(path)+'.tmp')
    with temporary.open('w') as f:
        f.write(content)
        f.flush()
        os.fsync(f.fileno())
    os.replace(temporary, path)


def fingerprint(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rows_from_parts(parts,lower,upper,partitions,mode):
    rows=[]
    for n in range(lower,upper+1):
        pieces=sorted((r for (order,_),r in parts.items() if order==n),key=lambda r:r['residue'])
        modulus=partitions if n>=10 else 1
        row=dict(n=n,mode=mode,complete=len(pieces)==modulus,completed_parts=len(pieces),parts=modulus)
        row.update({key:sum(r[key] for r in pieces) for key in fields(mode)})
        row['worker_seconds']=sum(r['worker_seconds'] for r in pieces)
        e=row['eulerian_graphs']
        totals=dict(graphs_QLC=e,braidings=e+row['both_graphs'])
        for suffix,prefix,total_key,extra_key in [('dstar','dstar','star_sigma0_QLCs','star_sigma1_on_eulerian'),('d','d','sigma0_QLCs','sigma1_QLCs_on_eulerian')]:
            if total_key not in row: continue
            histogram={str(k):row[f'{prefix}_{k}'] for k in range(71) if row[f'{prefix}_{k}']}
            row['histogram_'+suffix]=histogram
            assert sum(histogram.values())==e
            assert sum((1<<int(k))*v for k,v in histogram.items())==row[total_key]
            excess='positive_excess' if suffix=='dstar' else 'positive_excess_d'
            assert row[total_key]==2*e-row[f'{prefix}_0']+row[excess]
            examples={}
            for piece in pieces:
                for k,code in piece['examples_'+suffix].items(): examples.setdefault(k,code)
            row['examples_'+suffix]=examples
            row[total_key+'_per_eulerian']=row[total_key]/e if e else None
            key='star_QLCs' if suffix=='dstar' else 'QLCs'
            row[key+'_on_eulerian']=row[total_key]+row[extra_key]
            totals[key]=row[key+'_on_eulerian']
        if mode!='all':
            suffix='dstar' if mode=='star' else 'd'
            row['histogram']=row['histogram_'+suffix]
            row['examples']=row['examples_'+suffix]
        if mode in ('full','all'):
            for key in ('flat_graphs','co_eulerian_graphs'):
                row[key]=[g for piece in pieces for g in piece[key]]
            assert len(row['flat_graphs'])==row['flat_star_QLCs_on_eulerian']
            assert len(row['co_eulerian_graphs'])==row['both_graphs']
            totals.update(flat_QLCs=row['flat_QLCs_on_eulerian'],flat_star_QLCs=row['flat_star_QLCs_on_eulerian'])
        row['all_graphs_scope']=bool(n%2)
        row['all_graphs_totals']=totals if n%2 else None
        if mode=='all' and n%2:
            row['star_fraction']=totals['star_QLCs']/totals['QLCs'] if totals['QLCs'] else None
            row['flat_fraction_among_star']=totals['flat_star_QLCs']/totals['star_QLCs'] if totals['star_QLCs'] else None
        rows.append(row)
    return rows

def export(output,parts,args):
    rows=rows_from_parts(parts,args.min_n,args.max_n,args.parts,args.mode)
    data=dict(algorithm=ALGORITHM,mode=args.mode,
        scope='Connected Eulerian graph isomorphism classes. Connection assignments, before graph automorphisms. Both braidings counted when present. At odd order covers all QLC-bearing graphs; at even order excludes odd-degree co-Eulerian graphs.',
        partial_rows='Only complete=true rows are exhaustive. Partial rows are not estimates.',rows=rows)
    atomic_write(output,json.dumps(data,indent=2)+'\n')
    buffer=io.StringIO(newline=''); writer=csv.DictWriter(buffer,fieldnames=['n']+fields(args.mode));writer.writeheader()
    for row in rows:
        if row['complete']: writer.writerow({key:row[key] for key in writer.fieldnames})
    atomic_write(output.with_suffix('.csv'),buffer.getvalue())
    return rows

def run(args, output, geng):
    checkpoint = Path(str(output)+'.checkpoint.sqlite')
    if output.exists() and not checkpoint.exists():
        raise ValueError('Output exists without a counting checkpoint; choose a new --output path.')
    config = dict(algorithm=ALGORITHM, mode=args.mode, parts=args.parts,
                  geng_sha256=fingerprint(geng),
                  core_sha256=fingerprint(Path(__file__).with_name('eulerian_core.py')),
                  dimension_sha256=fingerprint(Path(__file__).with_name('followup_core.py')),
                  wrapper_sha256=fingerprint(__file__),
                  parser_sha256=fingerprint(Path(__file__).with_name('qlc_graph_counting.py')),
                  library_sha256=fingerprint(library_path()))
    connection = sqlite3.connect(checkpoint)
    try:
        connection.execute('PRAGMA synchronous=FULL')
        connection.execute('CREATE TABLE IF NOT EXISTS metadata (id INTEGER PRIMARY KEY, value TEXT)')
        connection.execute('CREATE TABLE IF NOT EXISTS parts (n INTEGER, residue INTEGER, value TEXT, PRIMARY KEY(n,residue))')
        stored = connection.execute('SELECT value FROM metadata WHERE id=1').fetchone()
        if stored and json.loads(stored[0]) != config:
            raise ValueError('Checkpoint uses different code, geng or --parts; keep those unchanged or choose a new output.')
        if not stored:
            connection.execute('INSERT INTO metadata VALUES (1,?)',(json.dumps(config),))
            connection.commit()
        parts = {(n,r):json.loads(value) for n,r,value in connection.execute('SELECT n,residue,value FROM parts')}
        tasks = [(n,r,args.parts if n>=10 else 1,geng,args.mode)
                 for n in range(args.min_n,args.max_n+1)
                 for r in range(args.parts if n>=10 else 1) if (n,r) not in parts]
        export(output,parts,args)
        if not tasks:
            print('All requested orders are already complete.',flush=True)
            return
        context = multiprocessing.get_context('spawn')
        stop = context.Event()
        def request_stop(signum, frame):
            stop.set()
        previous = signal.signal(signal.SIGINT,request_stop)
        started = time.monotonic(); last = started
        deadline = started + args.hours*3600 if args.hours else float('inf')
        pending = {}; iterator = iter(tasks)
        def enqueue(executor):
            if stop.is_set(): return
            task = next(iterator,None)
            if task is not None: pending[executor.submit(count_partition,task)] = task
        try:
            with ProcessPoolExecutor(max_workers=args.workers,mp_context=context,
                                     initializer=initialise_worker,initargs=(stop,)) as executor:
                for _ in range(args.workers): enqueue(executor)
                while pending:
                    if time.monotonic() >= deadline: stop.set()
                    done,_ = wait(pending,timeout=1,return_when=FIRST_COMPLETED)
                    for future in done:
                        task = pending.pop(future)
                        try: result = future.result()
                        except BaseException:
                            stop.set();raise
                        if result is not None:
                            key = (result['n'],result['residue'])
                            connection.execute('INSERT INTO parts VALUES (?,?,?)',(*key,json.dumps(result)))
                            connection.commit()
                            parts[key] = result
                            if sum(n==result['n'] for n,r in parts)==result['modulus']:
                                rows = export(output,parts,args)
                                row = next(r for r in rows if r['n']==result['n'])
                                print('Complete: '+json.dumps({k:v for k,v in row.items() if k not in ('flat_graphs','co_eulerian_graphs')}),flush=True)
                        enqueue(executor)
                    now = time.monotonic()
                    if now-last>=args.progress_seconds:
                        rows=export(output,parts,args)
                        row=next((r for r in rows if not r['complete']),rows[-1])
                        print(f'n={row["n"]}: {row["completed_parts"]}/{row["parts"]} partitions saved; '
                              f'{row["eulerian_graphs"]:,} Eulerian graphs saved; elapsed {(now-started)/3600:.2f}h',flush=True)
                        last=now
        finally:
            stop.set()
            signal.signal(signal.SIGINT,previous)
            export(output,parts,args)
        if any(not r['complete'] for r in rows_from_parts(parts,args.min_n,args.max_n,args.parts,args.mode)):
            print('Stopped with partial results. Repeat the command to resume completed partitions.',flush=True)
        else:
            print(f'All orders complete in {time.monotonic()-started:.1f}s this session.',flush=True)
    finally:
        connection.close()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=('star','full','all'),default='star',help='star: d*; full: d and flatness; all: both in one pass')
    p.add_argument('--min-n',type=int,default=3)
    p.add_argument('--max-n',type=int,default=9)
    p.add_argument('--geng',default=str(ROOT/'nauty/geng'))
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--parts',type=int,default=4096,help='keep fixed when resuming')
    p.add_argument('--hours',type=float,default=0)
    p.add_argument('--progress-seconds',type=float,default=30)
    p.add_argument('--output',default='eulerian-counts.json')
    args=p.parse_args()
    if not 3<=args.min_n<=args.max_n<=13: p.error('require 3 <= min-n <= max-n <= 13')
    if args.workers<1 or args.parts<1 or args.hours<0 or args.progress_seconds<=0: p.error('invalid worker, partition or time setting')
    geng=shutil.which(args.geng)
    if not geng: p.error('geng executable not found')
    output=Path(args.output).resolve()
    if output.suffix!='.json': p.error('--output must end in .json')
    output.parent.mkdir(parents=True,exist_ok=True)
    with open(str(output)+'.lock','a') as lock:
        try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError: p.error('another counter is writing this output')
        try: run(args,output,str(Path(geng).resolve()))
        except (ValueError,RuntimeError,OSError) as error: p.error(str(error))
if __name__=='__main__': main()
