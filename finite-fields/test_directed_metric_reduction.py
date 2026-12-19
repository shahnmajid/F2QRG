"""Independent checks of directed metric reduction and scan counting."""
import itertools,json,gzip,unittest
from read_catalogue import records, DATA
from pathlib import Path
from qlc_finite_fields import Field,Calculus,graphs
from qlc_ff_scan import calculate_chunk
from directed_metric_reduction import metric_space,decode_directed_metric


def direct_check(calc,values):
    g=dict(zip(calc.arrows,values));p=calc.f.p
    return all((g[a,b]+g[d,a]-g[a,d]-g[d,c])%p==0
        for a,b,c,d in itertools.permutations(range(calc.n),4)
        if all(e in g for e in ((a,b),(b,c),(c,d),(d,a))))


class ReductionTests(unittest.TestCase):
    def test_metric_sets_against_brute_force(self):
        cases=[(n,3,e) for n in (2,3,4) for e in graphs(n)]
        cases += [(4,5,[(0,1),(1,2),(2,3),(0,3)]),(4,9,[(0,1),(1,2),(2,3),(0,3)])]
        for n,q,e in cases:
            c=Calculus(n,e,Field(q));space=metric_space(c);got=[]
            for i in range(space['normalised_candidates']):
                g=decode_directed_metric(c,i)
                if g is not None:got.append(tuple(g[a] for a in c.arrows))
            expected={v for tail in itertools.product(range(1,c.f.p),repeat=len(c.arrows)-1)
                      if direct_check(c,v:=(1,)+tail)}
            self.assertEqual(set(got),expected,(n,q,e));self.assertEqual(len(got),len(set(got)))

    def test_five_vertex_population_and_saved_support(self):
        decoded={};total=0
        for gid,e in enumerate(graphs(5)):
            c=Calculus(5,e,Field(3));values=set()
            for i in range(metric_space(c)['normalised_candidates']):
                g=decode_directed_metric(c,i)
                if g is not None:values.add(tuple(g[a] for a in c.arrows))
            decoded[gid]=values;total+=len(values)
        self.assertEqual(total,5259)
        for q in (3,9):
            support=list(records('directed',5,q))
            self.assertEqual(len(support),75)
            for r in support:
                self.assertIn(tuple(r['metric']),decoded[r['graph_id']])

    def test_solver_and_rejected_candidate_counts(self):
        for n in (3,4):
            expected={}
            name='f3-directed.jsonl' if n==3 else 'f3-n4-directed.jsonl'
            with gzip.open(DATA/'test-cases.json.gz','rt') as src:
                for edges,counts in json.load(src)[name].items():
                    expected[tuple(map(tuple,json.loads(edges)))]=counts
            for gid,e in enumerate(graphs(n)):
                c=Calculus(n,e,Field(3));num=metric_space(c)['normalised_candidates']
                cfg=dict(field=3,n=n,metrics='directed',metric_reduction='directed-square-linear-v1',timeout=30,curvature=False,max_alpha=0)
                r=calculate_chunk((cfg,gid,e,0,num));self.assertTrue(r['complete'])
                got=[2*r['counts'][k] for k in ('braidings','QLCs','star_QLCs','metrics_with_QLCs','metrics_with_star_QLCs')]
                self.assertEqual(got,expected[tuple(sorted(map(tuple,e)))])
                self.assertLessEqual(r['valid_normalised_metrics'],num)

if __name__=='__main__':unittest.main()
