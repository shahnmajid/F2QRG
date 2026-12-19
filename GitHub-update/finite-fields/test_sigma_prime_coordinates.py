import itertools,json,unittest
import gzip
from read_catalogue import DATA
from qlc_finite_fields import Calculus,Field,sigma_solutions
from sigma_prime_coordinates import solutions
from classify_directed_complete import classify

class ExactSolverChecks(unittest.TestCase):
    def test_prime_coordinate_enumerations(self):
        for n,edges in [(3,[(0,1),(1,2)]),(3,list(itertools.combinations(range(3),2))),(4,[(0,1),(1,2),(2,3),(0,3)])]:
            c=Calculus(n,edges,Field(9));metric={e:1 for e in c.arrows};sets=[]
            for method in (sigma_solutions,solutions):
                values=set()
                iterator=method(c,metric,60,0) if method is sigma_solutions else method(c,metric,60)
                for v,status in iterator:
                    if v is not None:values.add(tuple(v))
                self.assertEqual(status,'complete');sets.append(values)
            self.assertEqual(*sets)
    def test_nonconstant_complete_classification(self):
        for filename in ['k6-f9-mixed-source-reduced.json','f9-n7-directed-resolved-852-3.json']:
            with gzip.open(DATA/'test-cases.json.gz','rt') as src:
                known=json.load(src)[filename]
            result=classify(9,known['source_weights'])
            self.assertEqual({tuple(v) for v in known['lambda']},{tuple(f['lambda']) for f in result['families']})
if __name__=='__main__':unittest.main()
