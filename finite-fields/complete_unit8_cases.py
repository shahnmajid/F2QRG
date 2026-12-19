#!/usr/bin/env python3
"""Exhaustive reductions for unit-metric K4,4 and K2,2,2,2.

No star, invertibility or symmetry restriction is imposed. The necessity
proof is in unit8-multipartite-reduction-20261215.txt. Every resulting
family is checked against the original tensor equations by analyse_sigma.
The optional merge writes a new database and opens its source read-only.
"""
import argparse
import hashlib
import itertools as it
import json
from pathlib import Path
import sqlite3
import time

from qlc_finite_fields import Field, Calculus, analyse_sigma, graphs
from qlc_unit_scan import atomic_json, save, summary, export

CASES = {'k44': 4572, 'k2222': 11112}


def solve_case(name, q):
    start = time.monotonic()
    f = Field(q)
    edges = list(graphs(8))[CASES[name]]
    expected = ({(x,y) for x in range(4) for y in range(4,8)} if name == 'k44'
                else {(x,y) for x,y in it.combinations(range(8),2) if x//2 != y//2})
    assert {tuple(e) for e in edges} == expected, 'Graph catalogue numbering changed'
    calc = Calculus(8, edges, f)
    metric = {e:1 for e in calc.arrows}
    families = []
    parameters = []
    if name == 'k44':
        # r(A -> B)=x, r(B -> A)=y. Necessarily 4xy=x+y, 4(x+y)=6.
        for x,y in it.product(range(q),repeat=2):
            total = f.add[x][y]
            if f.mul[4%f.p][f.mul[x][y]] != total:
                continue
            if f.mul[4%f.p][total] != 6%f.p:
                continue
            values = [f.add[x if b<4 else y][f.neg[int(a==c)]]
                      for a,b,c in calc.paths]
            families.append(analyse_sigma(calc,metric,values))
            parameters.append(dict(x=x,y=y))
        method = 'complete bipartite reduction to 4xy=x+y and 4(x+y)=6'
    else:
        # The necessity proof excludes odd characteristic entirely.
        # In characteristic two all solutions have a constant r on arrows.
        if f.p == 2:
            for r in range(q):
                values = [f.add[r][f.neg[int(a==c)]] for a,b,c in calc.paths]
                families.append(analyse_sigma(calc,metric,values))
                parameters.append(dict(r=r))
        method = 'four twin-parts reduction: no odd-characteristic solutions; uniform r in characteristic two'
    weights = [1]*len(calc.arrows)
    record = dict(type='metric_complete',
                  key=json.dumps([8,edges,weights],separators=(',',':')),
                  n=8,edges=edges,arrows=calc.arrows,two_paths=calc.paths,
                  alpha_edges=calc.alpha_edges,metric=weights,
                  edge_symmetric=True,metric_real=True,complete=True,status='complete',
                  braidings=len(families),
                  invertible_braidings=sum(s['invertible_sigma'] for s in families),
                  star_braidings=sum(s['sigma_star_preserving'] for s in families),
                  QLCs=sum(s['QLCs'] for s in families),
                  star_QLCs=sum(s['star_QLCs'] for s in families),
                  flat_QLCs=None,flat_star_QLCs=None,families=families,
                  seconds=time.monotonic()-start,completion_method=method)
    record['star_QRGs'] = record['star_QLCs']
    return dict(graph=name,graph_id=CASES[name],field=q,complete=True,
                scope='all QLCs; no star or symmetry restriction',
                proof='unit8-multipartite-reduction-20261215.txt',
                parameters=parameters,record=record)


def complete_snapshot(source, destination, completions):
    """Copy the imported database and fill only the two F25 cases."""
    source, destination = source.resolve(), destination.resolve()
    if destination.exists():
        raise FileExistsError(f'Refusing to replace an existing database: {destination}')
    destination.parent.mkdir(parents=True,exist_ok=True)
    with sqlite3.connect(source.as_uri()+'?mode=ro',uri=True) as original:
        with sqlite3.connect(destination) as db:
            original.backup(db)
            config = json.loads(db.execute('SELECT config FROM metadata').fetchone()[0])
            assert config['n'] == 8 and config['metrics'] == 'unit'
            assert config['braiding_scope'] == 'all'
            assert config['graphs'] == 11117
            assert config['catalogue_sha256'] == '34d392742cef9875bd82cf795fda2e516fc1eb5550b131b03e9c17f6cff21892'
            def preserved_digest(connection):
                digest = hashlib.sha256()
                query = ('SELECT * FROM results WHERE NOT (field=25 AND graph_id IN (4572,11112)) '
                         'ORDER BY field,graph_id')
                for row in connection.execute(query):
                    digest.update(json.dumps(row,separators=(',',':')).encode())
                    digest.update(b'\n')
                return digest.hexdigest()
            before = preserved_digest(db)
            for result in completions:
                assert result['field'] == 25 and result['complete']
                graph_id,record = result['graph_id'],result['record']
                old = db.execute('SELECT complete,record FROM results WHERE field=25 AND graph_id=?',
                                 (graph_id,)).fetchone()
                if old and old[0]:
                    old_families = {tuple(s['lambda']):s for s in json.loads(old[1])['families']}
                    assert old_families == {tuple(s['lambda']):s for s in record['families']}
                save(db,(25,graph_id,record))
            assert preserved_digest(db) == before
            assert db.execute('PRAGMA quick_check').fetchone() == ('ok',)
            report = summary(db,destination,config,finished=True)
            assert report['complete'], 'Other graph cases remain incomplete'
            export(db,destination,config,fields=[25])
            atomic_json(destination.with_suffix('.provenance.json'),dict(
                source=str(source),completed_cases=[(25,r['graph_id']) for r in completions],
                preserved_rows_sha256=before,all_other_rows_unchanged=True,
                proof='unit8-multipartite-reduction-20261215.txt',
                created_unix=time.time()))
    return report


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--field',type=int,default=25)
    ap.add_argument('--case',choices=['both',*CASES],default='both')
    ap.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parent/'results')
    ap.add_argument('--merge-source',type=Path,help='Read-only imported unit8 SQLite database')
    ap.add_argument('--merged-output',type=Path,help='New completed SQLite database (must not exist)')
    args = ap.parse_args()
    if bool(args.merge_source) != bool(args.merged_output):
        ap.error('--merge-source and --merged-output must be used together')
    if args.merge_source and (args.field != 25 or args.case != 'both'):
        ap.error('Completing the unit8 snapshot requires --field 25 --case both')
    args.output_dir.mkdir(parents=True,exist_ok=True)
    completions = []
    for name in (CASES if args.case=='both' else [args.case]):
        result = solve_case(name,args.field)
        completions.append(result)
        path = args.output_dir/f'f{args.field}-n8-{name}-completion.json'
        atomic_json(path,result)
        print(json.dumps(dict(graph=name,field=args.field,complete=True,
                              parameters=result['parameters'],
                              **{k:result['record'][k] for k in
                                 ('braidings','star_braidings','QLCs','star_QLCs','seconds')},
                              output=str(path))),flush=True)
    if args.merge_source:
        report = complete_snapshot(args.merge_source,args.merged_output,completions)
        print(json.dumps(report),flush=True)


if __name__ == '__main__':
    main()
