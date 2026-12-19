#!/usr/bin/env python3
"""Read positive QLC records, rebuild counts or write selected JSON Lines. Standard library only."""
import argparse
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parent / 'data'
MODES = ('unit','symmetric','directed')
COLUMNS = ['M','M_star','B','B_star','Q','Q_star']


def records(mode, n=None, field=None, graph_id=None):
    """One representative per common real scaling. Graph indices start at zero."""
    with gzip.open(DATA/(mode+'.jsonl.gz'), 'rt', encoding='utf8') as src:
        for line in src:
            r=json.loads(line)
            if all(v is None or r[k]==v for k,v in (('n',n),('field',field),('graph_id',graph_id))):
                yield r


def counts(mode, r):
    """Validate the coordinate ranges, dimensions and totals before restoring scales."""
    q=r['field']
    p={4:2,9:3,25:5}.get(q,q)
    scale=1 if mode=='unit' else p-1
    edges=r['edges']
    a=sorted((u,v) for x,y in edges for u,v in ((x,y),(y,x)))
    nbr=[set() for _ in range(r['n'])]
    for x,y in a:
        nbr[x].add(y)
    L=sum(len(s)**2 for s in nbr)
    D=sum(bool(nbr[x]&nbr[y]) for x,y in a)
    w=r['metric']
    g=dict(zip(a,w,strict=True))
    if w[0]!=1 or not all(0<v<p for v in w):
        raise ValueError('Invalid scale or weight')
    if mode=='unit' and set(w)!={1} or mode=='symmetric' and any(g[x,y]!=g[y,x] for x,y in a):
        raise ValueError('Metric class mismatch')
    seen=set()
    Bstar=Q=Qstar=0
    for f in r['families']:
        lam=tuple(f['lambda'])
        basis=f['alpha_basis']
        star=f['star_alpha_basis']
        if lam in seen or len(lam)!=L or any(len(v)!=D for v in basis+(star or [])):
            raise ValueError('Duplicate braiding or malformed coordinates')
        seen.add(lam)
        if not all(0<=x<q for v in [lam]+basis+(star or []) for x in v):
            raise ValueError('Invalid field value')
        full=q**len(basis)
        fixed=p**len(star) if star is not None else 0
        if (full,fixed,star is not None)!=(f['QLCs'],f['star_QLCs'],f['sigma_star_preserving']):
            raise ValueError('Inconsistent family size')
        Bstar+=int(star is not None)
        Q+=full
        Qstar+=fixed
    if not seen:
        raise ValueError('Empty positive record')
    return [scale*x for x in (1,int(Bstar>0),len(seen),Bstar,Q,Qstar)]


def summaries(mode,n=None,field=None,graph_id=None,by_graph=False):
    subtotals=defaultdict(lambda:[0]*6)
    edges={}
    seen=set()
    for r in records(mode,n,field,graph_id):
        k=r['n'],r['field'],r['graph_id']
        key=k,tuple(r['metric'])
        if key in seen or edges.setdefault(k,r['edges'])!=r['edges']:
            raise ValueError('Duplicate metric or conflicting graph')
        seen.add(key)
        subtotals[k]=[u+v for u,v in zip(subtotals[k],counts(mode,r))]
    totals=defaultdict(lambda:[0]*8)
    for (order,q,i),vals in sorted(subtotals.items()):
        if by_graph:
            yield [mode,order,q,i,json.dumps(edges[order,q,i],separators=(',',':')),*vals]
        key=order,q
        totals[key]=[x+y for x,y in zip(totals[key],[1,int(vals[1]>0),*vals])]
    if not by_graph:
        for (order,q),vals in sorted(totals.items()):
            yield [mode,order,q,*vals]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--metrics',choices=MODES)
    for opt in ('n','field','graph-id'):
        ap.add_argument('--'+opt,type=int)
    group=ap.add_mutually_exclusive_group()
    group.add_argument('--records',action='store_true')
    group.add_argument('--by-graph',action='store_true')
    args=ap.parse_args()
    writer=csv.writer(sys.stdout,lineterminator='\n')
    if not args.records:
        writer.writerow(['metrics','n','field']+(['graph_id','edges'] if args.by_graph else ['G','G_star'])+COLUMNS)
    for mode in ([args.metrics] if args.metrics else MODES):
        selection=(mode,args.n,args.field,args.graph_id)
        if args.records:
            for r in records(*selection):
                print(json.dumps(dict(metrics=mode,**r),separators=(',',':')))
        else:
            writer.writerows(summaries(*selection,by_graph=args.by_graph))


if __name__=='__main__':
    main()
