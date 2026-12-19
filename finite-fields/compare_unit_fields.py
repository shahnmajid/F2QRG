#!/usr/bin/env python3
"""Compare completed unit-metric families over Fp and its quadratic extension."""
import argparse
import json
from pathlib import Path
from qlc_finite_fields import read_results


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path); ap.add_argument('extension',type=Path)
    ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--n',type=int,help='Restrict the comparison to this order')
    args=ap.parse_args()
    a,b=read_results(args.base),read_results(args.extension)
    p=a[0]['field']['order']; extension=b[0]['field']
    if extension['order']!=p*p or extension['conjugation']!='a -> a^p':
        ap.error('Expected Fp and Fp^2 with Frobenius conjugation')
    for data in [a,b]:
        if data[0]['settings']['metrics']!='unit':ap.error('This comparison is for unit metrics')
    def keyed(data):
        return {(r['n'],tuple(map(tuple,r['edges']))):r for r in data if r.get('type')=='metric_complete'}
    left,right=keyed(a),keyed(b)
    rows=[]; omitted=[]
    for key in sorted(set(left)|set(right)):
        if args.n is not None and key[0]!=args.n:continue
        x,y=left.get(key),right.get(key)
        if not x or not y or not x['complete'] or not y['complete']:
            omitted.append(dict(n=key[0],edges=key[1])); continue
        old={tuple(f['lambda']):f for f in x['families'] if f['sigma_star_preserving']}
        new={tuple(f['lambda']):f for f in y['families'] if f['sigma_star_preserving']}
        if not old.keys()<=new.keys():raise ValueError('A base-field *-braiding is missing in the completed extension data')
        inherited=[dict(lambda_values=k,base_alpha_dimension=f['alpha_dimension'],
                        base_star_dimension=f['star_alpha_dimension'],
                        extension_star_dimension=new[k]['star_alpha_dimension'],
                        base_star_QLCs=f['star_QLCs'],extension_star_QLCs=new[k]['star_QLCs'])
                   for k,f in old.items()]
        rows.append(dict(n=key[0],edges=key[1],base_star_QLCs=x['star_QLCs'],
                         extension_star_QLCs=y['star_QLCs'],inherited=inherited,
                         new_star_braidings=len(new.keys()-old.keys()),
                         new_star_QLCs=sum(new[k]['star_QLCs'] for k in new.keys()-old.keys())))
    result=dict(base_field=p,extension_field=p*p,compared_graphs=len(rows),
                omitted_graphs=omitted,complete_comparison=not omitted,
                totals={k:sum(r[k] for r in rows) for k in
                        ['base_star_QLCs','extension_star_QLCs','new_star_braidings','new_star_QLCs']},graphs=rows)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({**{k:v for k,v in result.items() if k not in ['graphs','omitted_graphs']},
                      'omitted_graphs':len(omitted)},indent=2))


if __name__=='__main__':main()
