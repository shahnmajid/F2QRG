#!/usr/bin/env python3
"""Exact tests of the edge-symmetric square reduction."""
import itertools as it
import json
from pathlib import Path
import random
import gzip
import unittest
from read_catalogue import DATA, records

from qlc_finite_fields import Field,Calculus,graphs
from qlc_ff_scan import square_metric_classes,decode_metric

ROOT=Path(__file__).resolve().parent


class Tests(unittest.TestCase):
    def test_reduced_f5_scan_matches_unrestricted(self):
        # Compare the independent square-reduced scan with the unrestricted catalogue.
        with gzip.open(DATA/'test-cases.json.gz','rt') as src:
            reduced=json.load(src)['f5_square_check']
        def coords(families):
            return {tuple(f['lambda']):(f['alpha_basis'],f['star_alpha_basis']) for f in families}
        self.assertEqual({(i,tuple(m)):coords(fs) for i,m,fs in reduced},
            {(r['graph_id'],tuple(r['metric'])):coords(r['families']) for r in records('symmetric',5,5)})

    def test_known_edge_classes(self):
        for n,es,expected in [
            (4,[(0,1),(1,2),(2,3),(0,3)],2),
            (4,list(it.combinations(range(4),2)),3),
            (5,list(it.combinations(range(5),2)),1),
            (5,[(0,1),(1,2),(2,3),(3,4),(0,4)],5),
            (5,[(0,x) for x in range(1,5)],4)]:
            c=Calculus(n,es,Field(5))
            classes=square_metric_classes(c)
            self.assertEqual(len(classes),expected)
            self.assertEqual(sorted(e for group in classes for e in group),list(c.edges))
            self.assertEqual(classes[0][0],c.edges[0])
            decoded={tuple(decode_metric(c,i,'symmetric',True)[e] for e in c.arrows)
                     for i in range(4**(expected-1))}
            self.assertEqual(len(decoded),4**(expected-1))

    def test_original_tensor_polynomial_identity(self):
        for q in [3,4,5,9]:
            f=Field(q)
            for n,es in [(4,[(0,1),(1,2),(2,3),(0,3)]),
                         (4,list(it.combinations(range(4),2))),
                         (5,list(it.combinations(range(5),2))),
                         (6,[(a,b) for a in range(3) for b in range(3,6)])]:
                calc=Calculus(n,es,f);p=calc.p
                rng=random.Random(20261215+q+n)
                weights={e:rng.randrange(1,q) for e in calc.edges}
                metric={e:weights[tuple(sorted(e))] for e in calc.arrows}
                equations={}
                def put(path,poly):equations[path]=p.add(equations.get(path,{}),poly)
                for (a,b),g in metric.items():
                    for x in calc.neighbors[a]:put((x,a,b,a),{():g})
                    for d in calc.neighbors[a]:
                        for (bb,c,dd),v in calc.sigma_symbolic((b,a,d)).items():
                            for (aa,u,cc),w in calc.sigma_symbolic((a,bb,c)).items():
                                put((aa,u,cc,dd),p.scale(p.mul(v,w),f.neg[g]))
                for a,b,c,d in it.permutations(range(n),4):
                    if not all(e in metric for e in [(a,b),(b,c),(c,d),(d,a)]):continue
                    lhs={}
                    for path,sign in [((a,b,c,d),1),((a,d,c,d),f.neg[1]),
                                      ((a,b,a,d),f.neg[1]),((a,d,a,d),1)]:
                        lhs=p.add(lhs,p.scale(equations.get(path,{}),sign))
                    value=f.add[metric[a,b]][f.neg[metric[c,d]]]
                    self.assertEqual(lhs,{():value} if value else {})

    def test_existing_supporting_metrics(self):
        for r in records('symmetric'):
            c=Calculus(r['n'],r['edges'],Field(r['field']))
            metric=dict(zip(c.arrows,r['metric']))
            for group in square_metric_classes(c):
                self.assertEqual(len({metric[e] for e in group}),1,(r['n'],r['graph_id']))


if __name__=='__main__':unittest.main()
