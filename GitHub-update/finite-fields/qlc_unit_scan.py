#!/usr/bin/env python3
"""Parallel unrestricted unit-metric counts, with one atomic checkpoint per graph.

One parent writes SQLite. Workers enumerate all braidings and compute full
and star-compatible alpha spaces. JSONL/CSV exports use the serial format.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import fcntl
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import signal
import sqlite3
import time

from qlc_finite_fields import Field, Calculus, graphs, sigma_solutions, analyse_sigma

FIELDS = [3, 4, 5, 7, 9, 11, 13]
COUNTS = ('braidings', 'star_braidings', 'QLCs', 'star_QLCs')


def atomic_json(path, value):
    temp = path.with_suffix(path.suffix + '.tmp')
    with temp.open('w') as out:
        json.dump(value, out, indent=2)
        out.write('\n')
        out.flush()
        os.fsync(out.fileno())
    temp.replace(path)


def worker_init():
    # The parent handles Ctrl-C, commits finished graphs, and terminates workers.
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def calculate(job):
    q, n, graph_id, edges, timeout = job
    start = time.monotonic()
    calc = Calculus(n, edges, Field(q))
    metric = {e: 1 for e in calc.arrows}
    families = []
    reduction = None
    if n >= 5 and len(calc.edges) == n*(n-1)//2:
        from complete_unit_classification import classify_complete
        reduction = classify_complete(n, q)
        families = reduction['families']
        status = 'complete' if reduction['complete'] else 'timeout'
    else:
        for values, status in sigma_solutions(calc, metric, timeout, 0):
            if values is not None:
                families.append(analyse_sigma(calc, metric, values))
    weights = [1] * len(calc.arrows)
    record = dict(type='metric_complete',
                  key=json.dumps([n, edges, weights], separators=(',', ':')),
                  n=n, edges=edges, arrows=calc.arrows, two_paths=calc.paths,
                  alpha_edges=calc.alpha_edges, metric=weights,
                  edge_symmetric=True, metric_real=True,
                  complete=status == 'complete', status=status,
                  braidings=len(families),
                  invertible_braidings=sum(f['invertible_sigma'] for f in families),
                  star_braidings=sum(f['sigma_star_preserving'] for f in families),
                  QLCs=sum(f['QLCs'] for f in families),
                  star_QLCs=sum(f['star_QLCs'] for f in families),
                  flat_QLCs=None, flat_star_QLCs=None,
                  families=families, seconds=time.monotonic() - start)
    record['star_QRGs'] = record['star_QLCs']
    if reduction is not None:
        record['completion_method'] = reduction['method']
        record['classification_version'] = reduction['classification_version']
    return q, graph_id, record


def save(db, result):
    q, graph_id, r = result
    with db:
        db.execute('INSERT OR REPLACE INTO results VALUES (?,?,?,?,?,?,?,?,?)',
                   (q, graph_id, int(r['complete']), r['braidings'],
                    r['star_braidings'], str(r['QLCs']), str(r['star_QLCs']), r['seconds'],
                    json.dumps(r, separators=(',', ':'))))


def summary(db, path, config, active=(), interrupted=False, finished=False):
    rows = []
    for q in config['fields']:
        tested = completed = 0
        totals = dict.fromkeys(COUNTS, 0)
        for values in db.execute('SELECT complete,braidings,star_braidings,QLCs,star_QLCs FROM results WHERE field=?', (q,)):
            tested += 1
            completed += values[0]
            for k, v in zip(COUNTS, values[1:]):
                totals[k] += int(v)
        row = dict(field=q, expected_graphs=config['graphs'], tested_graphs=tested,
                   completed_graphs=completed, complete=completed == config['graphs'], **totals)
        rows.append(row)
    value = dict(n=config['n'], fields=rows,
                 complete=all(r['complete'] for r in rows),
                 counts_are_lower_bounds_unless_complete=True,
                 curvature_computed=False, active=list(active),
                 interrupted=interrupted, finished_process=finished,
                 updated_unix=time.time())
    atomic_json(path.with_suffix('.summary.json'), value)
    return value


def export(db, path, config, fields=None):
    """Stream exports, retaining at most one graph's families in memory."""
    columns = ['n', 'edges', 'metric', 'edge_symmetric', 'metric_real', 'complete',
               'status', 'braidings', 'invertible_braidings', 'star_braidings',
               'QLCs', 'star_QLCs', 'star_QRGs', 'flat_QLCs', 'flat_star_QLCs', 'seconds']
    for q in config['fields'] if fields is None else fields:
        target = path.parent / f'f{q}-n{config["n"]}-unit-counts.jsonl'
        meta = dict(type='meta', version='parallel-unit-1', field=Field(q).description(),
                    settings=dict(field=q, min_n=config['n'], max_n=config['n'],
                                  metrics='unit', involution='auto', curvature=False),
                    source_database=path.name, graph_catalogue_sha256=config['catalogue_sha256'],
                    braiding_scope='all', counts='all labelled connections on one representative of each connected graph isomorphism class')
        if target.exists():
            with target.open() as old:
                if json.loads(old.readline()) != meta:
                    raise ValueError(f'Export belongs to another run: {target}')
        temp = target.with_suffix('.jsonl.tmp')
        csv_path = target.with_suffix('.csv')
        csv_temp = target.with_suffix('.csv.tmp')
        tested = complete = 0
        totals = dict.fromkeys(COUNTS, 0)
        with temp.open('w') as out, csv_temp.open('w', newline='') as csv_out:
            out.write(json.dumps(meta, separators=(',', ':')) + '\n')
            writer = csv.DictWriter(csv_out, fieldnames=columns)
            writer.writeheader()
            for (raw,) in db.execute('SELECT record FROM results WHERE field=? ORDER BY graph_id', (q,)):
                out.write(raw + '\n')
                r = json.loads(raw)
                writer.writerow({k: r[k] for k in columns})
                tested += 1
                complete += r['complete']
                for k in COUNTS:
                    totals[k] += r[k]
            for handle in (out, csv_out):
                handle.flush()
                os.fsync(handle.fileno())
        temp.replace(target)
        csv_temp.replace(csv_path)
        atomic_json(target.with_suffix('.run.json'),
                    dict(field=Field(q).description(), expected_graphs=config['graphs'],
                         tested_graphs=tested, completed_graphs=complete,
                         complete=complete == config['graphs'], curvature_complete=False,
                         totals=totals, source_database=path.name))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n', type=int, required=True)
    ap.add_argument('--fields', type=int, nargs='+', default=FIELDS)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--timeout', type=float, default=300, help='Seconds per graph and field; 0 unlimited')
    ap.add_argument('--max-jobs', type=int, default=0, help='Bounded test pass; 0 means all remaining cases')
    ap.add_argument('--export-only', action='store_true')
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if not 2 <= args.n <= 8 or args.workers < 1 or min(args.timeout, args.max_jobs) < 0:
        ap.error('Invalid order, worker count or limit')
    if len(set(args.fields)) != len(args.fields):
        ap.error('Fields must be distinct')
    for q in args.fields:
        Field(q)
    catalogue = list(graphs(args.n))
    config = dict(version=1, n=args.n, fields=sorted(args.fields), graphs=len(catalogue),
                  catalogue_sha256=hashlib.sha256(json.dumps(catalogue).encode()).hexdigest(),
                  metrics='unit', braiding_scope='all', curvature=False)
    path = args.output.resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    lock = path.with_suffix('.lock').open('a')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        ap.error('This unit scan is already running')
    db = sqlite3.connect(path)
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('PRAGMA synchronous=FULL')
    db.executescript('''CREATE TABLE IF NOT EXISTS metadata (config TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS results (
          field INTEGER, graph_id INTEGER, complete INTEGER,
          braidings INTEGER, star_braidings INTEGER, QLCs TEXT, star_QLCs TEXT,
          seconds REAL, record TEXT NOT NULL, PRIMARY KEY(field,graph_id));''')
    encoded = json.dumps(config, sort_keys=True)
    old = db.execute('SELECT config FROM metadata').fetchone()
    if old and old[0] != encoded:
        previous = json.loads(old[0])
        if (set(previous['fields']) < set(config['fields']) and
                dict(previous, fields=config['fields']) == config):
            added = sorted(set(config['fields']) - set(previous['fields']))
            with db:
                db.execute('UPDATE metadata SET config=?', (encoded,))
            print(f'Adding fields {added}; existing completed results are retained.', flush=True)
        else:
            ap.error('Different settings or graph catalogue: use a new output directory')
    if not old:
        db.execute('INSERT INTO metadata VALUES (?)', (encoded,))
        db.commit()
    done = set(db.execute('SELECT field,graph_id FROM results WHERE complete=1'))
    completed = {q: sum(field == q for field, _ in done) for q in config['fields']}
    jobs = ((q, args.n, i, edges, args.timeout)
            for i, edges in enumerate(catalogue) for q in config['fields'] if (q, i) not in done)
    pending = []
    submitted = 0
    interrupted = False
    pool = None
    def stop(signum, frame):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, stop)
    print(f'{len(catalogue)} graphs x {len(args.fields)} fields; {len(done)} already complete; '
          f'{args.workers} workers; timeout={args.timeout}', flush=True)
    summary(db, path, config)
    # Detect incompatible existing exports before doing any expensive work.
    export(db, path, config)
    try:
        if not args.export_only:
            pool = ProcessPoolExecutor(max_workers=args.workers,
                mp_context=multiprocessing.get_context('spawn'), initializer=worker_init)
            last_report = time.monotonic()
            exhausted = False
            while pending or not exhausted:
                while not exhausted and len(pending) < args.workers:
                    job = None if args.max_jobs and submitted >= args.max_jobs else next(jobs, None)
                    if job is None:
                        exhausted = True
                        break
                    pending.append((pool.submit(calculate, job), job[0], job[2]))
                    submitted += 1
                for item in pending[:]:
                    future, q, graph_id = item
                    if future.done():
                        result = future.result()
                        save(db, result)
                        pending.remove(item)
                        if result[2]['complete']:
                            completed[q] += 1
                            if completed[q] == config['graphs']:
                                export(db, path, config, fields=[q])
                                s = summary(db, path, config,
                                            [dict(field=f, graph_id=i) for _, f, i in pending])
                                row = next(r for r in s['fields'] if r['field'] == q)
                                print(f'Field F{q} complete: {completed[q]}/{config["graphs"]} graphs; '
                                      f'{row["braidings"]} braidings; {row["QLCs"]} QLCs; '
                                      f'{row["star_QLCs"]} star-QLCs. Exports saved.', flush=True)
                if time.monotonic() - last_report >= 30:
                    s = summary(db, path, config,
                                [dict(field=q, graph_id=i) for _, q, i in pending])
                    print(json.dumps(s), flush=True)
                    last_report = time.monotonic()
                if pending:
                    time.sleep(0.05)
            pool.shutdown(wait=True)
            pool = None
    except KeyboardInterrupt:
        interrupted = True
        print('Stopping workers. Finished graph checkpoints are retained.', flush=True)
        signal.signal(signal.SIGINT, signal.SIG_IGN)
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        for future, _, _ in pending:
            if future.done() and not future.cancelled() and future.exception() is None:
                save(db, future.result())
    finally:
        if pool is not None:
            # Explicit termination also works on Python versions before 3.14.
            processes = list(pool._processes.values())
            pool.shutdown(wait=False, cancel_futures=True)
            for process in processes:
                if process.is_alive():
                    process.terminate()
            for process in processes:
                process.join(3)
                if process.is_alive():
                    process.kill()
                    process.join()
        export(db, path, config)
        s = summary(db, path, config, interrupted=interrupted, finished=True)
        db.close()
        lock.close()
    print(json.dumps(s, indent=2), flush=True)
    return 130 if interrupted else 0


if __name__ == '__main__':
    raise SystemExit(main())
