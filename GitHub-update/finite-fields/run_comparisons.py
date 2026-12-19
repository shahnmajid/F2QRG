#!/usr/bin/env python3
"""Run a resumable field comparison. Each output has its own writer lock."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent


def study_fields(study):
    if study == 'f25-unit7':
        return [25]
    return [3, 4, 5, 7, 9, 11, 13] + ([25] if study == 'unit8' else [])


def report_completed_fields(path, announced):
    if not path.exists():
        return
    state = json.loads(path.read_text())
    for row in state.get('fields', []):
        q = row['field']
        if row['complete'] and q not in announced:
            print(f'Field F{q} complete: {row["completed_graphs"]}/{row["expected_graphs"]} graphs; '
                  f'{row["braidings"]} braidings; {row["QLCs"]} QLCs; '
                  f'{row["star_QLCs"]} star-QLCs.', flush=True)
            announced.add(q)


def stop_children(processes, grace=10):
    """Stop only this launcher's process groups and reap every child."""
    for sig,seconds in ((signal.SIGINT,grace),(signal.SIGTERM,3),(signal.SIGKILL,3)):
        for process,_,_ in processes:
            if process.poll() is None:
                try:os.killpg(process.pid,sig)
                except ProcessLookupError:pass
        deadline=time.monotonic()+seconds
        for process,_,_ in processes:
            if process.poll() is None:
                try:process.wait(timeout=max(0,deadline-time.monotonic()))
                except subprocess.TimeoutExpired:pass
        if all(process.poll() is not None for process,_,_ in processes):break
    for process,log,row in processes:
        process.wait()
        log.close()
        row.update(exit_code=process.returncode,finished_unix=time.time(),complete=False,interrupted=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('study',choices=['unit6','unit7','unit8','symmetric6','f25-unit5','f25-unit6','f25-unit7'])
    ap.add_argument('--timeout',type=float,default=300,help='Seconds per metric (default 300); 0 means unlimited; completed cases are skipped on retry')
    ap.add_argument('--workers',type=int,default=None,help='Total workers for unit7/unit8/f25-unit7 (default 8) or symmetric6 (default 4)')
    ap.add_argument('--wait',action='store_true',help='Wait for an earlier pass of this study to finish, then resume')
    args=ap.parse_args()
    if args.timeout<0 or (args.workers is not None and args.workers<1):ap.error('Use a nonnegative timeout and at least one worker')
    if args.study=='symmetric6' and args.workers is not None and args.workers<2:ap.error('symmetric6 requires at least two workers')
    parallel_unit = args.study in ('unit7','unit8','f25-unit7')
    if args.workers is not None and not parallel_unit and args.study!='symmetric6':
        print('Note: --workers applies to unit7, unit8, f25-unit7 and symmetric6. This older unit study uses one solver per field.',flush=True)
    if args.workers is None:args.workers=8 if parallel_unit else 4
    results=ROOT/'results'; results.mkdir(exist_ok=True)
    lock=(results/f'{args.study}-comparison.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|(0 if args.wait else fcntl.LOCK_NB))
    state=dict(study=args.study,started_unix=time.time(),runs=[])
    status=results/f'{args.study}-comparison-status.json'
    def save():
        tmp=status.with_suffix('.tmp')
        tmp.write_text(json.dumps(state,indent=2)+'\n'); tmp.replace(status)
    processes=[]
    announced=set()
    fields=[25] if args.study in ('f25-unit5','f25-unit6') else [3,9]
    try:
        for q in ([None] if parallel_unit else fields):
            if q is None:
                n=int(args.study[-1])
                scan_fields=study_fields(args.study)
                stem=results/f'{args.study}-counts'
                command=[sys.executable,'qlc_unit_scan.py','--n',str(n),
                         '--fields',*map(str,scan_fields),
                         '--workers',str(args.workers),'--timeout',str(args.timeout),
                         '--output',str(stem.with_suffix('.sqlite'))]
                summary=stem.with_suffix('.summary.json')
                log=stem.with_suffix('.log').open('a',buffering=1)
                log.write(f'\nStarting timeout={args.timeout} workers={args.workers} at {time.time()}\n')
                process=subprocess.Popen(command,cwd=ROOT,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                row=dict(fields=scan_fields,pid=process.pid,command=command,summary=str(summary),log=str(stem.with_suffix('.log')))
                state['runs'].append(row); processes.append((process,log,row)); save()
                print(f'Running {args.study}: fields {scan_fields}, {args.workers} workers shared across graphs. Progress: {stem.with_suffix(".log")}',flush=True)
                continue
            n=5 if args.study=='f25-unit5' else 6
            mode='symmetric' if args.study=='symmetric6' else 'unit'
            stem=results/f'f{q}-n{n}-{mode}-counts'
            command=[sys.executable]
            if mode=='symmetric':
                command+=['qlc_ff_scan.py','--field',str(q),'--n',str(n),
                          '--metrics','symmetric','--workers',str(args.workers//2),
                          '--batch-size','16','--output',str(stem.with_suffix('.sqlite'))]
                summary=stem.with_suffix('.summary.json')
            else:
                command+=['qlc_finite_fields.py','--field',str(q),'--min-n',str(n),
                          '--max-n',str(n),'--metrics','unit','--output',str(stem.with_suffix('.jsonl'))]
                summary=stem.with_suffix('.run.json')
            command+=['--timeout',str(args.timeout)]
            log=stem.with_suffix('.log').open('a',buffering=1)
            log.write(f'\nStarting timeout={args.timeout} at {time.time()}\n')
            process=subprocess.Popen(command,cwd=ROOT,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
            row=dict(field=q,pid=process.pid,command=command,summary=str(summary),log=str(stem.with_suffix('.log')))
            state['runs'].append(row); processes.append((process,log,row)); save()
        while processes:
            for process,log,row in processes[:]:
                if parallel_unit:
                    report_completed_fields(Path(row['summary']), announced)
                code=process.poll()
                if code is None:continue
                log.close(); row.update(exit_code=code,finished_unix=time.time())
                path=Path(row['summary'])
                row['complete']=code==0 and path.exists() and json.loads(path.read_text()).get('complete',False)
                if parallel_unit:
                    report_completed_fields(path, announced)
                processes.remove((process,log,row)); save()
            if processes:time.sleep(2)
    except KeyboardInterrupt:
        print('\nStopping the solver and waiting for it to exit...',flush=True)
        old_handler=signal.signal(signal.SIGINT,signal.SIG_IGN)
        try:stop_children(processes)
        finally:signal.signal(signal.SIGINT,old_handler)
        state.update(finished_unix=time.time(),all_complete=False,interrupted=True)
        save()
        print('Stopped. Completed results are retained. The same command resumes them.',flush=True)
        return 130
    except BaseException:
        stop_children(processes)
        raise
    state.update(finished_unix=time.time(),all_complete=all(r['complete'] for r in state['runs']))
    save(); print(json.dumps(state,indent=2),flush=True)


if __name__=='__main__':sys.exit(main())
