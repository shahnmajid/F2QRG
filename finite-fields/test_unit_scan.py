#!/usr/bin/env python3
"""Integration checks for parallel counts, checkpoints and launcher interruption."""
import json
import contextlib
import io
import itertools
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import subprocess
import sys
import tempfile
import time
import unittest

from qlc_finite_fields import graphs, read_results
from qlc_unit_scan import calculate
from check_complete_unit_rows import enumerate_complete, enumerate_complete_extension
from complete_unit_classification import classify_complete
from run_comparisons import study_fields, report_completed_fields

ROOT = Path(__file__).resolve().parent


def run(*args):
    return subprocess.run([sys.executable, *map(str, args)], check=True,
                          stdout=subprocess.DEVNULL, timeout=90)


class Tests(unittest.TestCase):
    def test_complete_graph_classification_and_timeout(self):
        for q in (3, 4):
            with tempfile.TemporaryDirectory() as d:
                serial = Path(d)/'serial.jsonl'
                run(ROOT/'qlc_finite_fields.py', '--field', q, '--graph', 'K5',
                    '--metrics', 'unit', '--timeout', '0', '--output', serial)
                expected = read_results(serial)[1]
                _, _, actual = calculate((q,5,0,expected['edges'],0))
                self.assertTrue(actual['complete'])
                self.assertEqual(actual['classification_version'], 1)
                self.assertEqual({tuple(f['lambda']):f for f in actual['families']},
                                 {tuple(f['lambda']):f for f in expected['families']})
        self.assertFalse(enumerate_complete(7,13,1e-12)['complete'])
        self.assertFalse(enumerate_complete_extension(7,9,1e-12)['complete'])

    def test_classification_matches_unrestricted_reduction(self):
        for n,q in ((5,2),(5,3),(5,4),(5,5),(5,7),(5,9),(6,3),(6,4),
                    (6,7),(7,3),(7,9),(8,3),(8,4)):
            expected = (enumerate_complete_extension if q in (4,9,25) else enumerate_complete)(n,q)
            actual = classify_complete(n,q)
            self.assertTrue(expected['complete'])
            self.assertEqual({tuple(f['lambda']):f for f in actual['families']},
                             {tuple(f['lambda']):f for f in expected['families']}, (n,q))
        # Overlapping uniform congruences and a distinguished-vertex family.
        self.assertEqual(classify_complete(9,5)['QLCs'], 6)
        self.assertEqual(classify_complete(8,17)['QLCs'], 8)
        self.assertEqual(classify_complete(8,25)['QLCs'], 1)

    def test_field_progress_and_safe_extension(self):
        self.assertEqual(study_fields('unit8'),[3,4,5,7,9,11,13,25])
        self.assertEqual(study_fields('unit7'),[3,4,5,7,9,11,13])
        self.assertEqual(study_fields('f25-unit7'),[25])
        with tempfile.TemporaryDirectory() as d:
            db = Path(d)/'counts.sqlite'
            base = [ROOT/'qlc_unit_scan.py','--n','3','--workers','8',
                    '--timeout','0','--output',db]
            run(*base,'--fields','3')
            with sqlite3.connect(db) as handle:
                before = dict(handle.execute('SELECT graph_id,record FROM results WHERE field=3'))
            process = subprocess.run([sys.executable,*map(str,base),'--fields','3','9'],
                                     check=True,capture_output=True,text=True,timeout=90)
            self.assertIn('Adding fields [9]',process.stdout)
            self.assertEqual(process.stdout.count('Field F9 complete:'),1)
            self.assertNotIn('Field F3 complete:',process.stdout)
            with sqlite3.connect(db) as handle:
                self.assertEqual(before,dict(handle.execute('SELECT graph_id,record FROM results WHERE field=3')))
            self.assertTrue(json.loads((Path(d)/'f9-n3-unit-counts.run.json').read_text())['complete'])
            output=io.StringIO()
            with contextlib.redirect_stdout(output):
                announced=set()
                report_completed_fields(db.with_suffix('.summary.json'),announced)
                report_completed_fields(db.with_suffix('.summary.json'),announced)
            self.assertEqual(output.getvalue().count('Field F3 complete:'),1)
            self.assertEqual(output.getvalue().count('Field F9 complete:'),1)

    def test_resume_reduces_only_unfinished_complete_graph(self):
        with tempfile.TemporaryDirectory() as d:
            db = Path(d)/'unit5.sqlite'
            command = [ROOT/'qlc_unit_scan.py', '--n', '5', '--fields', '9',
                       '--workers', '8', '--timeout', '0', '--output', db]
            run(*command, '--max-jobs', '20')
            with sqlite3.connect(db) as handle:
                before = dict(handle.execute('SELECT graph_id,record FROM results'))
            self.assertEqual(len(before),20)
            run(*command)
            with sqlite3.connect(db) as handle:
                after = dict(handle.execute('SELECT graph_id,record FROM results'))
            self.assertTrue(all(after[k]==v for k,v in before.items()))
            self.assertEqual(len(after),21)
            new = json.loads(next(v for k,v in after.items() if k not in before))
            self.assertEqual(new['classification_version'],1)
            self.assertTrue(new['complete'])
            self.assertEqual((new['QLCs'],new['star_QLCs']),(9,3))

    def test_bundled_catalogues(self):
        for n, count in ((6, 112), (7, 853), (8, 11117)):
            catalogue = json.loads((ROOT / f'graphs{n}.json').read_text())
            self.assertEqual(len(list(graphs(n))), count)
            self.assertEqual(len({g['graph6'] for g in catalogue['graphs']}), count)
            for g in catalogue['graphs']:
                s = g['graph6']
                self.assertEqual(ord(s[0]) - 63, n)
                bits = [(ord(c)-63) >> k & 1 for c in s[1:] for k in range(5, -1, -1)]
                pairs = [(i, j) for j in range(1, n) for i in range(j)]
                self.assertEqual({tuple(e) for e in g['edges']},
                                 {e for e, b in zip(pairs, bits) if b})
                reached = {0}
                while True:
                    more = reached | {v for u, v in g['edges'] if u in reached} | {u for u, v in g['edges'] if v in reached}
                    if more == reached:
                        break
                    reached = more
                self.assertEqual(len(reached), n)

    def test_serial_equivalence_and_resume(self):
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            db = folder / 'unit3.sqlite'
            command = [ROOT/'qlc_unit_scan.py', '--n', '3', '--fields', '3', '9',
                       '--workers', '8', '--timeout', '0', '--output', db]
            run(*command)
            self.assertTrue(json.loads(db.with_suffix('.summary.json').read_text())['complete'])
            for q in (3, 9):
                serial = folder / f'serial{q}.jsonl'
                run(ROOT/'qlc_finite_fields.py', '--field', q, '--min-n', '3', '--max-n', '3',
                    '--metrics', 'unit', '--timeout', '0', '--output', serial)
                a = read_results(serial)[1:]
                output = folder/f'f{q}-n3-unit-counts.jsonl'
                b = read_results(output)[1:]
                self.assertEqual(len(a), len(b))
                for x, y in zip(a, b):
                    for key in ('key', 'complete', 'braidings', 'star_braidings', 'QLCs', 'star_QLCs'):
                        self.assertEqual(x[key], y[key])
                    fx = {tuple(f['lambda']): f for f in x['families']}
                    fy = {tuple(f['lambda']): f for f in y['families']}
                    self.assertEqual(fx, fy)
            original = {p.name: p.read_bytes() for p in folder.glob('f*-counts.jsonl')}
            run(*command)
            for name, content in original.items():
                self.assertEqual((folder/name).read_bytes(), content)

    def test_larger_orders_all_fields(self):
        for n in (7, 8):
            with tempfile.TemporaryDirectory() as d:
                db = Path(d)/f'unit{n}.sqlite'
                fields=study_fields(f'unit{n}')
                run(ROOT/'qlc_unit_scan.py', '--n', n, '--workers', '8', '--timeout', '0',
                    '--fields',*fields,'--max-jobs',2*len(fields),'--output',db)
                summary = json.loads(db.with_suffix('.summary.json').read_text())
                self.assertFalse(summary['complete'])
                self.assertEqual([r['field'] for r in summary['fields']],fields)
                self.assertTrue(all(r['completed_graphs'] == 2 for r in summary['fields']))

    def test_launcher_interrupt_and_resume(self):
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            for name in ('run_comparisons.py', 'qlc_unit_scan.py', 'qlc_finite_fields.py',
                         'complete_unit_classification.py', 'graphs8.json'):
                shutil.copy2(ROOT/name, folder/name)
            with (folder/'launcher.log').open('w') as log:
                proc = subprocess.Popen([sys.executable, str(folder/'run_comparisons.py'),
                                         'unit8', '--workers', '8', '--timeout', '0'],
                                        stdout=log, stderr=log, start_new_session=True)
                driver_pid = None
                try:
                    deadline = time.monotonic()+30
                    status_path = folder/'results/unit8-comparison-status.json'
                    db_path = folder/'results/unit8-counts.sqlite'
                    while time.monotonic() < deadline:
                        if status_path.exists():
                            status = json.loads(status_path.read_text())
                            if status['runs']:
                                driver_pid = status['runs'][0]['pid']
                        if db_path.exists():
                            with sqlite3.connect(db_path) as db:
                                try:
                                    if db.execute('SELECT count(*) FROM results').fetchone()[0] >= 8:
                                        break
                                except sqlite3.OperationalError:
                                    pass
                        time.sleep(.1)
                    else:
                        self.fail('Launcher did not checkpoint results')
                    with sqlite3.connect(db_path) as db:
                        before = dict(((q,i), r) for q,i,r in db.execute('SELECT field,graph_id,record FROM results WHERE complete=1'))
                    self.assertTrue(before)
                    proc.send_signal(signal.SIGINT)
                    self.assertEqual(proc.wait(timeout=25), 130)
                    self.assertTrue(json.loads(status_path.read_text())['interrupted'])
                    summary = json.loads(db_path.with_suffix('.summary.json').read_text())
                    self.assertTrue(summary['interrupted'])
                    self.assertFalse(summary['complete'])
                    # No solver or executor worker remains in the driver's group.
                    deadline = time.monotonic()+3
                    while time.monotonic() < deadline:
                        try:
                            os.killpg(driver_pid, 0)
                        except ProcessLookupError:
                            break
                        time.sleep(.05)
                    else:
                        self.fail('A worker remains in the driver process group')
                    self.assertEqual(status['runs'][0]['fields'],study_fields('unit8'))
                    run(folder/'qlc_unit_scan.py', '--n', '8', '--workers', '8',
                        '--fields',*study_fields('unit8'),
                        '--timeout', '1', '--max-jobs', '8', '--output', db_path)
                    with sqlite3.connect(db_path) as db:
                        self.assertEqual(db.execute('PRAGMA integrity_check').fetchone()[0], 'ok')
                        after = dict(((q,i), r) for q,i,r in db.execute('SELECT field,graph_id,record FROM results WHERE complete=1'))
                    for key, r in before.items():
                        self.assertEqual(after[key], r)
                    self.assertGreater(len(after), len(before))
                finally:
                    if proc.poll() is None:
                        proc.kill()
                        proc.wait()
                    if driver_pid is not None:
                        try:
                            os.killpg(driver_pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass


if __name__ == '__main__':
    unittest.main()
