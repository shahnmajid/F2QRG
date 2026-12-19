#!/usr/bin/env python3
"""Group a finite-field run by graph and edge symmetry of the metric."""
import argparse
import csv
import json
from pathlib import Path
from qlc_finite_fields import read_results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    records=read_results(args.input)
    groups={}
    for r in records:
        if r['type']!='metric_complete':
            continue
        key=(r['n'],json.dumps(r['edges']),r['edge_symmetric'])
        g=groups.setdefault(key,dict(field=records[0]['field']['order'],n=r['n'],edges=r['edges'],
                                    edge_symmetric=r['edge_symmetric'],metrics_tested=0,
                                    complete_metrics=0,metrics_with_QLCs=0,metrics_with_star_QRGs=0,
                                    braidings=0,QLCs=0,star_QLCs=0,star_QRGs=0,flat_QLCs=0,flat_star_QLCs=0))
        g['metrics_tested']+=1
        g['complete_metrics']+=r['complete']
        g['metrics_with_QLCs']+=r['QLCs']>0
        g['metrics_with_star_QRGs']+=r['star_QRGs']>0
        for k in ('braidings','QLCs','star_QLCs','star_QRGs','flat_QLCs','flat_star_QLCs'):
            g[k]=None if g[k] is None or r[k] is None else g[k]+r[k]
    output=args.output or args.input.with_suffix('.summary.csv')
    if not groups:
        parser.error('No metric records')
    with output.open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(next(iter(groups.values()))))
        writer.writeheader()
        writer.writerows(groups.values())
    print(output)
    print('Counts include all weight assignments tested, without quotienting by graph automorphisms.')
    print('Use the .run.json coverage report: incomplete groups give lower bounds, not final totals.')


if __name__=='__main__':
    main()
