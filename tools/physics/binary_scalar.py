"""Exact binary-scalar moments, averaged over star QLCs and star lifts.

The real Smith action supplies the Boltzmann weight, but M is computed
from the F_2 QRG scalar, not from the real Smith scalar.
"""
import importlib.util
import itertools
import json
import math
import random
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = Path(__file__).parent
sys.path.insert(0, str(ROOT))
from qlc_graph_counting import adjacency, dimensions
from compute import analyse


def structure(N):
    n = len(N)
    ns = [set(v for v in range(n) if N[x] >> v & 1) for x in range(n)]
    edges = [(x, y) for x in range(n) for y in sorted(ns[x]) if x < y]
    parent = {e: e for e in edges}
    active = set()
    def find(e):
        if parent[e] != e:
            parent[e] = find(parent[e])
        return parent[e]
    for x, y, z in itertools.combinations(range(n), 3):
        if y in ns[x] and z in ns[x] and z in ns[y]:
            tri = [(x, y), (x, z), (y, z)]
            active.update(tri)
            for e in tri[1:]:
                parent[find(e)] = find(tri[0])
    roots = sorted({find(e) for e in active})
    ci = {e: roots.index(find(e)) for e in active}
    assert len(roots) == dimensions(N)[1]
    # Affine masks: bit zero is the constant, other bits are independent
    # uniform lift parameters. The last coefficient is 1 + sum(others).
    lift = {}
    j = 1
    for x in range(n):
        neighbours = sorted(ns[x])
        pivot = 1
        for v in neighbours[:-1]:
            lift[x, v] = 1 << j
            pivot ^= 1 << j
            j += 1
        lift[x, neighbours[-1]] = pivot
    return ns, ci, lift, j-1


def scalar_forms(ns, ci, lift, alpha):
    """Scal(t) = sum_{x~t} a_xt sum_{v in N(x) cap N(t)} lambda_v^{xx}."""
    forms = []
    for t in range(len(ns)):
        f = 0
        for x in ns[t]:
            c = ci.get(tuple(sorted((x, t))))
            if c is not None and alpha >> c & 1:
                for v in ns[x] & ns[t]:
                    f ^= lift[x, v]
        forms.append(f)
    return forms


def probability(f):
    return Fraction(f & 1) if f < 2 else Fraction(1, 2)


def joint_probability(f, g):
    if f < 2 or g < 2:
        return probability(f)*probability(g)
    if f >> 1 == g >> 1:
        return Fraction(1, 2) if f == g else Fraction(0)
    return Fraction(1, 4)


def moments(forms):
    n = len(forms)
    first = sum(map(probability, forms), Fraction(0))
    second = first + 2*sum((joint_probability(f, g)
                            for f, g in itertools.combinations(forms, 2)), Fraction(0))
    return first/n, second/(n*n)


def verify_small_graphs(catalogues):
    spec = importlib.util.spec_from_file_location('direct_qlc', ROOT/'qlc-enumerator.py')
    direct = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = direct
    spec.loader.exec_module(direct)
    rng = random.Random(20261129)
    comparisons = exact_lift_cases = 0
    for n in range(3, 7):
        for r in catalogues[n]:
            N = adjacency(r['graph6'].encode(), n)
            ns, ci, lift, nfree = structure(N)
            graph = direct.graph_from_graph6(r['graph6'])
            system = direct.QLCSystem(graph)
            for alpha in range(2**r['dstar']):
                forms = scalar_forms(ns, ci, lift, alpha)
                values = [False]*len(system.variable_names)
                for (x,v,z), j in system.lambda_var.items():
                    values[j] = x == z
                for (x,y), j in system.alpha_var.items():
                    values[j] = bool(alpha >> ci[tuple(sorted((x,y)))] & 1)
                assert system.sigma_star_preserving(values)
                assert system.alpha_star_preserving(values)
                curvature = system.all_curvatures_numeric(values)
                for repeat in range(8):
                    assignment = (rng.getrandbits(nfree) << 1) | 1
                    lambdas = {}
                    for x in range(n):
                        for b in range(x,n):
                            mids = sorted(ns[x] & ns[b])
                            if not mids:
                                continue
                            if x == b:
                                vals = {v:(lift[x,v] & assignment).bit_count()%2 for v in mids}
                            else:
                                vals = {v:rng.randrange(2) for v in mids[:-1]}
                                vals[mids[-1]] = 1 ^ (sum(vals.values())%2)
                            assert sum(vals.values())%2 == 1
                            lambdas[x,b] = lambdas[b,x] = vals
                    scal = [0]*n
                    for (x,t), terms in curvature.items():
                        for xx,v,b,c in terms:
                            assert xx == x
                            if c == t and b in ns[t]:
                                scal[t] ^= int(v == t) ^ lambdas[x,b][v]
                    expected = [(f & assignment).bit_count()%2 for f in forms]
                    assert scal == expected, (n,r['graph6'],alpha,scal,expected)
                    comparisons += 1
                if n <= 5:
                    vals = [Fraction(sum((f & ((u<<1)|1)).bit_count()%2 for f in forms),n)
                            for u in range(2**nfree)]
                    assert moments(forms) == (sum(vals)/len(vals),sum(v*v for v in vals)/len(vals))
                    exact_lift_cases += 1
    return dict(direct_curvature_contractions=comparisons,
                exhaustive_return_lift_moment_checks=exact_lift_cases)


def catalogues_through9():
    result = {}
    refs=json.loads((ROOT/'data/eulerian-full-through11.json').read_text())['rows']
    for n in range(3,10):
        path = BASE/f'eulerian{n}-exact.json'
        if path.exists():
            result[n] = json.loads(path.read_text())['rows']
        else:
            codes=subprocess.check_output([str(ROOT/'nauty/geng'),'-cq',str(n)]).splitlines()
            rows=[]
            for code in codes:
                N=adjacency(code,n)
                if any(v.bit_count()%2 for v in N):
                    continue
                ns=[set(v for v in range(n) if N[x]>>v&1) for x in range(n)]
                rows.append(analyse(ns,f'n{n}-{len(rows)+1}',code.decode()))
            path.write_text(json.dumps(dict(n=n,complete=True,rows=rows),indent=2)+'\n')
            result[n]=rows
        expected=next(r['eulerian_graphs'] for r in refs if r['n']==n)
        assert len(result[n]) == expected
    return result


def main():
    catalogues=catalogues_through9()
    checks=verify_small_graphs(catalogues)
    print(checks,flush=True)
    graph_rows=[]
    for n,rows in catalogues.items():
        for r in rows:
            N=adjacency(r['graph6'].encode(),n)
            ns,ci,lift,nfree=structure(N)
            mu=mu2=Fraction(0)
            for a in range(2**r['dstar']):
                forms=scalar_forms(ns,ci,lift,a)
                v,w=moments(forms)
                assert 0 <= v*v <= w <= v <= 1
                if not a:
                    assert v == w == 0
                mu+=v;mu2+=w
            count=2**r['dstar']
            graph_rows.append(dict(n=n,graph6=r['graph6'],dstar=r['dstar'],star_QLCs=count,
                                   S=r['S'],mean_M=str(mu/count),mean_M2=str(mu2/count)))
        print('Completed',n,len(rows),'graphs',flush=True)
    output=[]
    for n in range(3,10):
        rows=[r for r in graph_rows if r['n']==n]
        for beta in [0,.5,1]:
            logs=[math.log(r['star_QLCs'])-beta*float(Fraction(r['S'])) for r in rows]
            offset=max(logs);weights=[math.exp(v-offset) for v in logs];total=sum(weights)
            mean=sum(w*float(Fraction(r['mean_M'])) for w,r in zip(weights,rows))/total
            second=sum(w*float(Fraction(r['mean_M2'])) for w,r in zip(weights,rows))/total
            output.append(dict(n=n,beta=beta,graphs=len(rows),star_QLCs=sum(r['star_QLCs'] for r in rows),
                               log_Z=offset+math.log(total),mean_M=mean,mean_M2=second,
                               sd_M=math.sqrt(max(0,second-mean*mean))))
    tri=next(r for r in output if r['n']==3 and r['beta']==0)
    assert abs(tri['mean_M']-.25)<1e-14
    assert abs(tri['mean_M2']-1/6)<1e-14
    out=dict(scope='Connected Eulerian graph isomorphism classes, sigma_0, all star alpha; uniform star lifts within each geometry; S_G(alpha)=0. Real Smith action supplies graph weights.',
             checks=checks,rows=output,graphs=graph_rows)
    (BASE/'binary-scalar-moments-through9.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
