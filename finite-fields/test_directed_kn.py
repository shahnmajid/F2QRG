"""Checks of the source-weight reduction and nonconstant K_n construction."""
import itertools as it
import random
import unittest
from qlc_finite_fields import Field,Calculus,analyse_sigma

class DirectedCompleteGraphTests(unittest.TestCase):
    def test_reduced_metric_polynomial_identity(self):
        for q in (3,5,7,9):
            f=Field(q);n=5;calc=Calculus(n,list(it.combinations(range(n),2)),f);p=calc.p
            rng=random.Random(q);h=[rng.randrange(1,q) for _ in range(n)]
            idx={e:i for i,e in enumerate(calc.arrows)}
            r={e:{(i,):1} for e,i in idx.items()}
            u={e:p.scale(r[e],h[e[0]]) for e in idx}
            def sm(path):
                x,y,z=path
                L=p.add(r[y,z],{():f.neg[f.mul[h[z]][f.inv[h[y]]]]} if x==z else {})
                out={v:dict(L) for v in calc.blocks[x,z]}
                out[path]=p.add(out[path],{():f.neg[1]})
                return out
            equations={}
            def put(path,poly):equations[path]=p.add(equations.get(path,{}),poly)
            for a,b in calc.arrows:
                for x in calc.neighbors[a]:put((x,a,b,a),{():h[a]})
                for d in calc.neighbors[a]:
                    for (bb,c,dd),v in sm((b,a,d)).items():
                        for (aa,z,cc),w in sm((a,bb,c)).items():put((aa,z,cc,dd),p.scale(p.mul(v,w),f.neg[h[a]]))
            H={}
            for a in range(n):
                H[a]={}
                for j in calc.neighbors[a]:
                    H[a]=p.add(H[a],p.add(r[j,a],{():f.neg[f.mul[h[a]][f.inv[h[j]]]]}))
            two=f.add[1][1]
            for a,b,c,d in it.product(range(n),repeat=4):
                if a==b or b==c or c==d:continue
                if a==d:
                    expected={}
                elif c==a:
                    # u_da -(H_a-1)u_ad - h_a(2-H_a)
                    expected=p.add(u[d,a],p.scale(p.mul(p.add(H[a],{():f.neg[1]}),u[a,d]),f.neg[1]))
                    expected=p.add(expected,p.scale(p.add({():two},p.scale(H[a],f.neg[1])),f.neg[h[a]]))
                else:
                    tau={():f.neg[1]}
                    for j in range(n):
                        if j not in (a,c):tau=p.add(tau,r[j,c])
                    expected=p.add(u[d,c],p.scale(p.mul(u[a,d],tau),f.neg[1]))
                self.assertEqual(equations.get((a,b,c,d),{}),expected,(q,a,b,c,d))

    def test_constructed_star_connections(self):
        for q,s in [(5,[1,1,1,2,2,3]),(7,[1,1,2,5,5]),(11,[1,1,4,6,10]),(25,[1,1,1,2,2,3])]:
            f=Field(q);n=len(s);calc=Calculus(n,list(it.combinations(range(n),2)),f)
            self.assertEqual(f.total(s),0)
            self.assertEqual(f.total(f.mul[x][x] for x in s),0)
            h=[f.inv[f.mul[x][x]] for x in s]
            metric={(x,y):h[x] for x,y in calc.arrows}
            vals=[]
            for x,y,z in calc.paths:
                ratio=f.mul[s[y]][f.inv[s[z]]]
                vals.append(f.neg[f.add[ratio][f.mul[ratio][ratio] if x==z else 0]])
            self.assertTrue(all(calc.p.evaluate(e,vals)==0 for e in calc.sigma_equations(metric)))
            self.assertEqual(calc.sigma_properties(vals),(True,True))
            record=analyse_sigma(calc,metric,vals)
            self.assertEqual(record['alpha_dimension'],0)
            self.assertEqual(record['star_QLCs'],1)

if __name__=='__main__':unittest.main()
