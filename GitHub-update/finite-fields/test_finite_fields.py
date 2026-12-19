#!/usr/bin/env python3
"""Exact checks for the exploratory finite-field enumerator."""
import argparse
import importlib.util
import itertools as it
from pathlib import Path
import sys
import json
import subprocess
import tempfile
import unittest

import z3
import qlc_finite_fields as q


def solutions(calc, metric):
    result = []
    for values,status in q.sigma_solutions(calc,metric,30,0):
        if values is None:
            assert status == "complete",status
        else:
            result.append(values)
    return result


class Tests(unittest.TestCase):
    def test_completion_and_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'run.jsonl'
            command=[sys.executable,str(Path(q.__file__)), '--field','3','--graph','K2',
                     '--metrics','directed','--curvature','--output',str(path)]
            def run(extra=()):
                subprocess.run(command+list(extra),check=True,stdout=subprocess.DEVNULL)
                return json.loads(path.with_suffix('.run.json').read_text())
            summary=run(['--max-metrics','1','--max-braidings','1'])
            self.assertFalse(summary['complete'])
            self.assertFalse(summary['curvature_complete'])
            with path.open('ab') as out:
                out.write(b'{"torn_record":')
            summary=run()
            self.assertTrue(summary['complete'])
            self.assertTrue(summary['curvature_complete'])
            records=q.read_results(path)[1:]
            self.assertEqual(len(records),4)
            self.assertTrue(all(r['braidings']==2 for r in records))
            content=path.read_bytes()
            run()
            self.assertEqual(path.read_bytes(),content)

    def test_field_arithmetic_and_symbolic_encoding(self):
        for order in [2,3,4,5,7,9,11,25,31]:
            f=q.Field(order)
            self.assertLess(order,2**f.width)
            for a,b in it.product(range(order),repeat=2):
                aa,bb=z3.BitVecVal(a,f.width),z3.BitVecVal(b,f.width)
                self.assertEqual(z3.simplify(f.zadd(aa,bb)).as_long(),f.add[a][b])
                self.assertEqual(z3.simplify(f.zmul(aa,bb)).as_long(),f.mul[a][b])
                self.assertEqual(z3.simplify(f.zbar(aa)).as_long(),f.bar[a])
                self.assertEqual(f.bar[f.add[a][b]],f.add[f.bar[a]][f.bar[b]])
                self.assertEqual(f.bar[f.mul[a][b]],f.mul[f.bar[a]][f.bar[b]])
                self.assertEqual(f.bar[f.bar[a]],a)
            for a,b,c in it.product(range(order),repeat=3):
                self.assertEqual(f.mul[a][f.add[b][c]],f.add[f.mul[a][b]][f.mul[a][c]])
            for a in range(1,order):
                self.assertEqual(f.mul[a][f.inv[a]],1)

    def test_f25_known_connections(self):
        f=q.Field(25)
        self.assertEqual([a for a in range(25) if f.bar[a]==a],list(range(5)))
        c=q.Calculus(2,[(0,1)],f)
        found=solutions(c,dict.fromkeys(c.arrows,1))
        self.assertEqual(len(found),24)
        self.assertEqual(sum(c.sigma_properties(v)[1] for v in found),6)
        for name,n in [('C5',5),('K4',4)]:
            c=q.Calculus(n,next(q.graphs(n,name)),f)
            values=[(0 if x==z else 1) if name=='K4' else
                    (1 if x==z else 2) for x,y,z in c.paths]
            alpha=[0]*len(c.alpha_edges)
            c.validate(dict.fromkeys(c.arrows,1),values,alpha)
            self.assertEqual(c.sigma_properties(values),(True,True))
            self.assertFalse(c.curvature(c.connection(values,alpha)))

    def test_star_only_search_matches_unrestricted(self):
        for order,n in [(3,2),(4,2),(9,2),(25,2),(3,3),(9,3),(25,3),(3,4),(4,4),(5,4),(9,4)]:
            c=q.Calculus(n,list(it.combinations(range(n),2)),q.Field(order))
            metric=dict.fromkeys(c.arrows,1)
            expected={tuple(v) for v in solutions(c,metric) if c.sigma_properties(v)[1]}
            actual=set()
            for values,status in q.sigma_solutions(c,metric,30,0,star_only=True):
                if values is not None:actual.add(tuple(values))
            self.assertEqual(status,'complete',(order,n))
            self.assertEqual(actual,expected,(order,n))

    def test_complete_graph_fixed_field_descent(self):
        for order,n,expected_sigma,expected_star in [(4,5,1,2),(4,6,1,2),(9,5,1,3),(9,6,11,11),(25,5,1,1)]:
            c=q.Calculus(n,list(it.combinations(range(n),2)),q.Field(order))
            metric=dict.fromkeys(c.arrows,1);families=[]
            for values,status in q.sigma_solutions(c,metric,30,0,star_only=True):
                if values is not None:
                    self.assertTrue(all(c.f.bar[v]==v for v in values))
                    family=q.analyse_sigma(c,metric,values,False)
                    self.assertTrue(all(c.f.bar[v]==v for a in family['star_alpha_basis'] for v in a))
                    families.append(family)
            self.assertEqual(status,'complete',(order,n))
            self.assertEqual(len(families),expected_sigma,(order,n))
            self.assertEqual(sum(f['star_QLCs'] for f in families),expected_star,(order,n))

    def test_symmetric_scanner_matches_direct_enumerator(self):
        from qlc_ff_scan import decode_metric,calculate_chunk
        for order in [3,9]:
            c=q.Calculus(3,list(it.combinations(range(3),2)),q.Field(order))
            expected={tuple(m[e] for e in c.arrows) for m in q.metrics(c,'symmetric','real',True)}
            actual={tuple(decode_metric(c,i,'symmetric')[e] for e in c.arrows) for i in range(4)}
            self.assertEqual(actual,expected)
            cfg=dict(field=order,n=3,metrics='symmetric',timeout=30,curvature=True,max_alpha=10000)
            result=calculate_chunk((cfg,0,c.edges,0,4))
            self.assertTrue(result['complete'])
            self.assertTrue(result['curvature_complete'])
            totals=dict(QLCs=0,star_QLCs=0,braidings=0)
            for metric in q.metrics(c,'symmetric','real',True):
                for values in solutions(c,metric):
                    r=q.analyse_sigma(c,metric,values,True)
                    totals['braidings']+=1
                    for k in ['QLCs','star_QLCs']:totals[k]+=r[k]
            for k,v in totals.items():self.assertEqual(result['counts'][k],v)
            self.assertEqual(result['by_metric_symmetry']['genuinely_directed']['QLCs'],0)

    def test_single_edge_all_directed_metrics(self):
        # Independent equations: sigma_x sigma_y = g_xy/g_yx and
        # the reverse equation force (g_xy/g_yx)^2=1. No alpha or Omega2.
        for order in [2,3,4,5,7,9]:
            f=q.Field(order)
            c=q.Calculus(2,[(0,1)],f)
            for g,h in it.product(range(1,order),repeat=2):
                metric={(0,1):g,(1,0):h}
                found={tuple(v) for v in solutions(c,metric)}
                expected=set()
                for sx,sy in it.product(range(order),repeat=2):
                    if f.mul[h][f.mul[sx][sy]]==g and f.mul[g][f.mul[sx][sy]]==h:
                        expected.add((f.add[sx][1],f.add[sy][1]))
                self.assertEqual(found,expected,(order,g,h))
                for values in found:
                    invertible,star=c.sigma_properties(values)
                    sx,sy=[f.add[v][f.neg[1]] for v in values]
                    self.assertTrue(invertible)
                    self.assertEqual(star,f.mul[sx][f.bar[sx]]==1 and f.mul[sy][f.bar[sy]]==1)
                    c.validate(metric,values,[])

    def test_f2_counts_all_connected_graphs_through_six(self):
        totals={2:(1,1,1,1),3:(1,4,2,3),4:(3,4,4,3),5:(None,23,9,1),6:(None,31,21,2)}
        for n in range(2,7):
            counts=[0,0,0,0]
            for edges in q.graphs(n):
                c=q.Calculus(n,edges,q.Field(2)); metric=dict.fromkeys(c.arrows,1)
                for values in solutions(c,metric):
                    r=q.analyse_sigma(c,metric,values,True)
                    counts=[a+b for a,b in zip(counts,[1,r['QLCs'],r['star_QLCs'],r['flat_QLCs']])]
            for observed,expected in zip(counts,totals[n]):
                if expected is not None:
                    self.assertEqual(observed,expected,(n,counts))

    def test_cycle_flip_over_all_fields(self):
        for order in [2,3,4,5,7,9]:
            f=q.Field(order); n=5
            c=q.Calculus(n,next(q.graphs(n,'C5')),f)
            values=[]
            for x,y,z in c.paths:
                # Nonreturn one-dimensional block: -1+lambda=1.
                # Return block: -I+J is the swap.
                values.append(1 if x==z else f.add[1][1])
            c.validate(dict.fromkeys(c.arrows,1),values,[])
            self.assertEqual(c.sigma_properties(values),(True,True))
            self.assertFalse(c.curvature(c.connection(values,[])))

    def test_star_alpha_semilinear_space_by_brute_force(self):
        for order in [3,4,9,25]:
            f=q.Field(order)
            c=q.Calculus(3,list(it.combinations(range(3),2)),f)
            metric=dict.fromkeys(c.arrows,1)
            for values in solutions(c,metric):
                basis=q.kernel(f,c.alpha_matrix(metric,values),len(c.alpha_edges))
                fixed,star_basis=c.star_alpha_basis(basis,values)
                actual=set()
                for alpha in q.vectors(f,basis,len(c.alpha_edges)):
                    amap=dict(zip(c.alpha_edges,alpha))
                    okay=True
                    for x,y in c.alpha_edges:
                        out={}
                        for path in c.blocks[(x,y)]:
                            for p,b in c.sigma(path[::-1],values).items():
                                q.accum(f,out,p,f.mul[f.bar[amap[(x,y)]]][b])
                        rhs={p:f.neg[amap[(y,x)]] for p in c.blocks[(y,x)] if amap[(y,x)]}
                        okay &= out==rhs
                    if okay:
                        actual.add(tuple(alpha))
                    # Independent definition on the connection itself:
                    # sigma dagger nabla(omega_xy) = -nabla(omega_yx).
                    conn=c.connection(values,alpha)
                    conn_star=True
                    for x,y in c.arrows:
                        lhs={}
                        for path,a in conn[(x,y)].items():
                            for r,b in c.sigma(path[::-1],values).items():
                                q.accum(f,lhs,r,f.mul[f.bar[a]][b])
                        rhs={p:f.neg[v] for p,v in conn[(y,x)].items()}
                        conn_star &= lhs==rhs
                    self.assertEqual(conn_star,okay and c.sigma_properties(values)[1])
                predicted={tuple(v) for v in q.vectors_with_coefficients(f,fixed,star_basis,len(c.alpha_edges))}
                self.assertEqual(actual,predicted)

    def test_f4_three_leaf_star_witnesses(self):
        f=q.Field(4)
        c=q.Calculus(4,[(0,3),(1,3),(2,3)],f)
        metric=dict.fromkeys(c.arrows,1)
        found=solutions(c,metric)
        self.assertEqual(len(found),2)
        for values in found:
            c.validate(metric,values,[])
            self.assertEqual(c.sigma_properties(values),(True,True))
            self.assertTrue(c.curvature(c.connection(values,[])))

    def test_k4_known_flat_connection_and_matching_metrics(self):
        for order in [2,3,4,5,7,9]:
            f=q.Field(order)
            c=q.Calculus(4,list(it.combinations(range(4),2)),f)
            values=[0 if x==z else 1 for x,y,z in c.paths]
            for a,b,d in it.product(range(1,order),repeat=3):
                metric={(x,y):{1:a,2:b,3:d}[x^y] for x,y in c.arrows}
                c.validate(metric,values,[0]*len(c.alpha_edges))
            self.assertFalse(c.curvature(c.connection(values,[0]*len(c.alpha_edges))))


def legacy_check(path):
    """Independent existing F2 solver, including every curvature coefficient."""
    sys.path.insert(0,str(path.parent))
    spec=importlib.util.spec_from_file_location('legacy_qlc',path)
    old=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=old
    spec.loader.exec_module(old)
    checked=0
    for n in range(2,7):
        for edges in q.graphs(n):
            c=q.Calculus(n,edges,q.Field(2))
            system=old.QLCSystem(old.Graph(n,tuple(edges)))
            metric=dict.fromkeys(c.arrows,1)
            for values in solutions(c,metric):
                basis=q.kernel(c.f,c.alpha_matrix(metric,values),len(c.alpha_edges))
                for alpha in q.vectors(c.f,basis,len(c.alpha_edges)):
                    assignment=[0]*len(system.variable_names)
                    for p,v in zip(c.paths,values):
                        assignment[system.lambda_var[p]]=v
                    for e,v in zip(c.alpha_edges,alpha):
                        assignment[system.alpha_var[e]]=v
                    system.validate_solution(assignment)
                    expected=system.all_curvatures_numeric(assignment)
                    actual=c.curvature(c.connection(values,alpha))
                    expected={e:set(v) for e,v in expected.items() if v}
                    actual={e:set(v) for e,v in actual.items() if v}
                    assert actual==expected,(n,edges,actual,expected)
                    checked+=1
    print('Independent legacy comparison:',checked,'QLCs, all curvature coefficients agree')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--legacy',type=Path)
    args,remaining=parser.parse_known_args()
    result=unittest.main(argv=[sys.argv[0]]+remaining,exit=False)
    if not result.result.wasSuccessful():
        sys.exit(1)
    if args.legacy:
        legacy_check(args.legacy.resolve())
