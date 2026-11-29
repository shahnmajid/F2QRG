"""Resumable graph-only QLC counts, including flatness, with parallel workers.

No solution database or solver is needed. Completed nauty res/mod partitions
are committed to SQLite. JSON includes explicitly marked partial rows; CSV
contains only complete orders. Repeat the same command to resume.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import csv
import fcntl
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import subprocess
import time
from qlc_graph_counting import adjacency, dimensions, COUNT_FIELDS, add_graph

ALGORITHM = 'qlc-graph-counts-v2-flat'
STOP = None


def initialise_worker(stop):
    global STOP
    STOP = stop
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def count_partition(task):
    n, residue, modulus, geng = task
    totals = dict.fromkeys(COUNT_FIELDS, 0)
    started = time.monotonic()
    command = [geng, '-cq', str(n)]
    if modulus > 1:
        command.append(f'{residue}/{modulus}')
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    try:
        for code in process.stdout:
            if totals['graphs'] % 4096 == 0 and STOP.is_set():
                return None
            add_graph(totals, adjacency(code, n))
        error = process.stderr.read().decode(errors='replace')
        if process.wait():
            if STOP.is_set():
                return None
            raise RuntimeError(f'geng failed: {error}')
        if STOP.is_set():
            return None
    finally:
        if process.poll() is None:
            process.terminate()
            process.wait()
    return dict(n=n, residue=residue, modulus=modulus,
                worker_seconds=time.monotonic()-started, **totals)


def atomic_write(path, content):
    temporary = Path(str(path)+'.tmp')
    with temporary.open('w') as f:
        f.write(content)
        f.flush()
        os.fsync(f.fileno())
    os.replace(temporary, path)


def fingerprint(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rows_from_parts(parts, lower, upper, partitions):
    rows = []
    for n in range(lower, upper+1):
        pieces = [r for (order,_),r in parts.items() if order == n]
        modulus = partitions if n >= 10 else 1
        row = dict(n=n, complete=len(pieces)==modulus,
                   completed_parts=len(pieces), parts=modulus)
        row.update({field:sum(r[field] for r in pieces) for field in COUNT_FIELDS})
        row['worker_seconds'] = sum(r['worker_seconds'] for r in pieces)
        rows.append(row)
    return rows


def export(output, parts, args):
    rows = rows_from_parts(parts, args.min_n, args.max_n, args.parts)
    data = dict(algorithm=ALGORITHM,
                scope='Connected graph representatives; individual QLCs, not automorphism orbits.',
                partial_rows='Only complete=true rows are exhaustive counts. Partial rows are not estimates.',
                rows=rows)
    atomic_write(output, json.dumps(data, indent=2)+'\n')
    import io
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=['n']+list(COUNT_FIELDS))
    writer.writeheader()
    for row in rows:
        if row['complete']:
            writer.writerow({key:row[key] for key in writer.fieldnames})
    atomic_write(output.with_suffix('.csv'), buffer.getvalue())
    return rows


def run(args, output, geng):
    checkpoint = Path(str(output)+'.checkpoint.sqlite')
    if output.exists() and not checkpoint.exists():
        raise ValueError('Output exists without a counting checkpoint; choose a new --output path.')
    config = dict(algorithm=ALGORITHM, parts=args.parts,
                  geng_sha256=fingerprint(geng),
                  core_sha256=fingerprint(Path(__file__).with_name('qlc_graph_counting.py')))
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
        tasks = [(n,r,args.parts if n>=10 else 1,geng)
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
                                print('Complete: '+json.dumps(row),flush=True)
                        enqueue(executor)
                    now = time.monotonic()
                    if now-last>=args.progress_seconds:
                        rows=export(output,parts,args)
                        row=next((r for r in rows if not r['complete']),rows[-1])
                        print(f'n={row["n"]}: {row["completed_parts"]}/{row["parts"]} partitions saved; '
                              f'{row["graphs"]:,} graphs saved; elapsed {(now-started)/3600:.2f}h',flush=True)
                        last=now
        finally:
            stop.set()
            signal.signal(signal.SIGINT,previous)
            export(output,parts,args)
        if any(not r['complete'] for r in rows_from_parts(parts,args.min_n,args.max_n,args.parts)):
            print('Stopped with partial results. Repeat the command to resume completed partitions.',flush=True)
        else:
            print(f'All orders complete in {time.monotonic()-started:.1f}s this session.',flush=True)
    finally:
        connection.close()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--min-n',type=int,default=2)
    p.add_argument('--max-n',type=int,default=10)
    p.add_argument('--geng',default='nauty/geng')
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--parts',type=int,default=4096,help='nauty partitions per order >=10; keep fixed when resuming')
    p.add_argument('--hours',type=float,default=0,help='stop after this many hours; zero means no time limit')
    p.add_argument('--progress-seconds',type=float,default=30)
    p.add_argument('--output',default='qlc-graph-counts.json')
    args=p.parse_args()
    if not 2<=args.min_n<=args.max_n<=62:p.error('require 2 <= min-n <= max-n <= 62 (short graph6 format)')
    if args.workers<1 or args.parts<1 or args.hours<0 or args.progress_seconds<=0:p.error('invalid worker, partition or time setting')
    geng=shutil.which(args.geng)
    if not geng:p.error('geng executable not found')
    output=Path(args.output).resolve()
    if output.suffix!='.json':p.error('--output must end in .json')
    output.parent.mkdir(parents=True,exist_ok=True)
    with open(str(output)+'.lock','a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:p.error('another counter is writing this output')
        try:run(args,output,str(Path(geng).resolve()))
        except (ValueError,RuntimeError) as error:p.error(str(error))

if __name__=='__main__':main()
