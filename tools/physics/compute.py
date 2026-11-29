"""Exact Lin--Lu--Yau curvature and S=2 sum_edges kappa.

Dual computation uses integral 1-Lipschitz potentials with f(x)=0,f(y)=1.
An independent integer min-cost transport computation checks the result.
No numerical LP tolerance or fitted epsilon derivative is used.
"""
from collections import deque, Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import lcm
from pathlib import Path
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from qlc_graph_counting import adjacency, dimensions


def neighbours(n, edges):
    N = [set() for _ in range(n)]
    for x, y in edges:
        N[x].add(y)
        N[y].add(x)
    return N


def distances(N):
    D = []
    for x in range(len(N)):
        d = [len(N) + 1] * len(N)
        d[x] = 0
        queue = deque([x])
        while queue:
            v = queue.popleft()
            for w in N[v]:
                if d[w] > d[v] + 1:
                    d[w] = d[v] + 1
                    queue.append(w)
        D.append(d)
    return D


def curvature_dual(N, D, x, y):
    """min (Delta f(x)-Delta f(y)), f(y)-f(x)=1, Lip(f)<=1.

    Difference constraints have integral vertices, so integer potentials
    suffice. Potentials on the two closed neighbourhoods extend to the
    whole graph by the metric Lipschitz extension formula.
    """
    dx, dy = len(N[x]), len(N[y])
    scale = lcm(dx, dy)
    support = (N[x] | N[y] | {x, y}) - {x, y}
    coefficient = {v: (scale // dx if v in N[x] else 0)
                       - (scale // dy if v in N[y] else 0) for v in support}
    domains = {v: range(max(-D[x][v], 1-D[y][v]),
                        min(D[x][v], 1+D[y][v])+1) for v in support}
    order = sorted(support, key=lambda v: (len(domains[v]), -abs(coefficient[v]), v))
    tail = [0] * (len(order)+1)
    for j in range(len(order)-1, -1, -1):
        v = order[j]
        tail[j] = tail[j+1] + min(coefficient[v]*a for a in domains[v])
    best = None
    witness = None
    assigned = {x: 0, y: 1}

    def visit(j, value):
        nonlocal best, witness
        if best is not None and value + tail[j] >= best:
            return
        if j == len(order):
            best, witness = value, dict(assigned)
            return
        v = order[j]
        for a in sorted(domains[v], key=lambda a: coefficient[v]*a):
            if all(abs(a-b) <= D[v][u] for u, b in assigned.items()):
                assigned[v] = a
                visit(j+1, value+coefficient[v]*a)
                del assigned[v]

    visit(0, scale + scale//dx)
    return Fraction(best, scale), witness


def curvature_transport(N, D, x, y):
    """Exact primal check at epsilon=1/100.

    On integral Lipschitz vertices the zeroth-order objective is integral
    and its epsilon slope has absolute value <=2. Thus epsilon<1/4 forces
    optimality on the face f(y)-f(x)=1: this is in the linear limit regime.
    """
    dx, dy = len(N[x]), len(N[y])
    scale = 100*lcm(dx, dy)
    left, right = sorted(N[x] | {x}), sorted(N[y] | {y})
    source = len(left)+len(right)
    sink = source+1
    residual = [[] for _ in range(sink+1)]

    def edge(u, v, capacity, cost):
        residual[u].append([v, len(residual[v]), capacity, cost])
        residual[v].append([u, len(residual[u])-1, 0, -cost])

    for j, v in enumerate(left):
        edge(source, j, 99*scale//100 if v == x else scale//(100*dx), 0)
    for j, v in enumerate(right):
        edge(len(left)+j, sink, 99*scale//100 if v == y else scale//(100*dy), 0)
    for j, u in enumerate(left):
        for k, v in enumerate(right):
            edge(j, len(left)+k, scale, D[u][v])
    flow = cost = 0
    while flow < scale:
        dist, previous = [float('inf')]*len(residual), [None]*len(residual)
        dist[source] = 0
        for _ in range(len(residual)-1):
            changed = False
            for u, es in enumerate(residual):
                for j, (v, rev, cap, c) in enumerate(es):
                    if cap and dist[u]+c < dist[v]:
                        dist[v], previous[v] = dist[u]+c, (u, j)
                        changed = True
            if not changed:
                break
        assert previous[sink] is not None
        amount, v = scale-flow, sink
        while v != source:
            u, j = previous[v]
            amount = min(amount, residual[u][j][2])
            v = u
        v = sink
        while v != source:
            u, j = previous[v]
            e = residual[u][j]
            e[2] -= amount
            residual[v][e[1]][2] += amount
            cost += amount*e[3]
            v = u
        flow += amount
    return 100*(1-Fraction(cost, scale))


def analyse(N, name, graph6=None):
    D = distances(N)
    assert all(d <= len(N)-1 for row in D for d in row)
    records = []
    scalars = [Fraction(0)]*len(N)
    for x in range(len(N)):
        for y in sorted(N[x]):
            if x >= y:
                continue
            kappa, witness = curvature_dual(N, D, x, y)
            primal = curvature_transport(N, D, x, y)
            assert kappa == primal, (name, x, y, kappa, primal)
            reverse, _ = curvature_dual(N, D, y, x)
            assert reverse == kappa
            scalars[x] += kappa
            scalars[y] += kappa
            records.append({'edge': [x, y], 'kappa': str(kappa),
                            'optimal_potential_on_support': witness})
    bits = [sum(1 << y for y in ns) for ns in N]
    d, ds = dimensions(bits)
    return {'name': name, 'n': len(N), 'graph6': graph6,
            'degrees': sorted(map(len, N)), 'edges': len(records),
            'edge_curvatures': dict(sorted(Counter(r['kappa'] for r in records).items())),
            'Scal_by_vertex': list(map(str, scalars)), 'S': str(sum(scalars)),
            'd': d, 'dstar': ds, 'star_Eulerian_QLCs': 2**ds,
            'edge_data': records}


def cycle(n):
    return neighbours(n, [(x, (x+1) % n) for x in range(n)])


def complete(n):
    return neighbours(n, combinations(range(n), 2))


def bouquet(a, b):
    edges = [(x, (x+1) % a) for x in range(a)]
    second = [0]+list(range(a, a+b-1))
    edges += list(zip(second, second[1:]+second[:1]))
    return neighbours(a+b-1, edges)


def same_graph(A, B):
    if len(A) != len(B) or sorted(map(len, A)) != sorted(map(len, B)):
        return False
    for p in permutations(range(len(A))):
        if all(len(A[x]) == len(B[p[x]]) for x in range(len(A))):
            if all({p[y] for y in A[x]} == B[p[x]] for x in range(len(A))):
                return True
    return False


def main():
    examples = [(f'C_{n}', cycle(n)) for n in range(3, 10)]
    examples += [('two triangles sharing one vertex', bouquet(3, 3)),
                 ('triangle and square sharing one vertex', bouquet(3, 4)),
                 ('three triangles sharing one edge', neighbours(5, [(0, 1)]+[(x, y) for x in [0, 1] for y in [2, 3, 4]])),
                 ('K_5', complete(5)), ('K_7', complete(7)),
                 ('K_{2,4}', neighbours(6, [(x, y) for x in [0, 1] for y in [2, 3, 4, 5]])),
                 ('four paths of lengths 1,2,2,3 with common endpoints', neighbours(6, [(0,1),(0,2),(2,1),(0,3),(3,1),(0,4),(4,5),(5,1)])),
                 ('3-sun', neighbours(6, [(0,1),(1,2),(2,0),(0,3),(1,3),(1,4),(2,4),(2,5),(0,5)])),
                 ('K_6 minus the double-star with two leaves at each centre', neighbours(6, [e for e in combinations(range(6),2) if e not in {(0,1),(0,2),(0,3),(1,4),(1,5)}])),
                 ('K_6 minus (K_{1,3} disjoint union K_2)', neighbours(6, [e for e in combinations(range(6),2) if e not in {(0,1),(0,2),(0,3),(4,5)}])),
                 ('octahedral graph K_{2,2,2}', neighbours(6, [e for e in combinations(range(6),2) if e not in {(0,1),(2,3),(4,5)}])),
                 ('two hexagons sharing one vertex', bouquet(6, 6))]
    results = [analyse(N, name) for name, N in examples]
    for r in results:
        if r['name'].startswith('C_'):
            n = r['n']
            assert Fraction(r['S']) == {3:9, 4:8, 5:5}.get(n, 0)
        if r['name'] in ['K_5','K_7']:
            assert Fraction(r['S']) == r['n']**2
    small = []
    for n in range(3, 7):
        process = subprocess.Popen([str(ROOT/'nauty/geng'), '-cq', str(n)], stdout=subprocess.PIPE)
        for raw in process.stdout:
            bits = adjacency(raw, n)
            if any(b.bit_count() % 2 for b in bits):
                continue
            N = [{y for y in range(n) if bits[x] >> y & 1} for x in range(n)]
            matches = [name for name, A in examples if same_graph(N, A)]
            assert len(matches) == 1, (n, raw, matches)
            small.append(analyse(N, matches[0], raw.decode().strip()))
        assert process.wait() == 0
    assert Counter(r['n'] for r in small) == {3:1,4:1,5:4,6:8}
    # Independent named identities outside the Eulerian selection.
    for n in range(2, 8):
        r = analyse(complete(n), f'validation K_{n}')
        assert Fraction(r['S']) == n*n
    for n in range(3, 8):
        N = neighbours(n, [(0, y) for y in range(1,n)])
        r = analyse(N, f'validation star {n}')
        assert all(Fraction(e['kappa']) == 2/Fraction(n-1) for e in r['edge_data'])
    report = {'convention': 'Lin-Lu-Yau limit, real unit edge lengths; S=sum_x sum_{y~x} kappa(x,y)',
              'method': 'Exact integral Lipschitz optimisation, independently checked by integer min-cost transport at epsilon=1/100 and edge reversal',
              'all_connected_Eulerian_through6': small, 'named_examples': results}
    out = Path(__file__).with_name('results.json')
    out.write_text(json.dumps(report, indent=2)+'\n')
    for r in small:
        print(r['n'], r['name'], 'S='+r['S'], 'edge curvatures='+str(r['edge_curvatures']), 'star geometries='+str(r['star_Eulerian_QLCs']), flush=True)
    print('Additional examples:')
    for r in results:
        if r['n'] > 6:
            print(r['name'], 'S='+r['S'], 'edge curvatures='+str(r['edge_curvatures']), flush=True)
    print('All exact primal/dual, symmetry, known-formula and enumeration checks passed.')


if __name__ == '__main__':
    main()
