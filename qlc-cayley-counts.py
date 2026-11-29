"""Count connected simple Cayley graphs for all groups of orders 2..13.

Enumerates every inverse-closed generating subset, then uses nauty labelg
for graph-isomorphism deduplication across subsets AND groups. No QLC
archive is required. Group elements are indexed with identity 0; complete
multiplication tables and all presentations are retained in the JSON output.
The nonabelian-only count excludes every graph with an abelian presentation,
even if that graph also has presentations over nonabelian groups.
"""
import argparse
import itertools
import json
import subprocess
from pathlib import Path


def table(elements, multiply):
    index = {x: i for i, x in enumerate(elements)}
    return [[index[multiply(x, y)] for y in elements] for x in elements]


def abelian(*orders):
    elements = list(itertools.product(*(range(n) for n in orders)))
    return table(elements, lambda x, y: tuple((a+b) % n for a,b,n in zip(x,y,orders)))


def dihedral(m):
    # r^a s^b, s r s = r^{-1}; group order 2m.
    elements = list(itertools.product(range(m), range(2)))
    return table(elements, lambda x,y: ((x[0]+(-1)**x[1]*y[0]) % m, (x[1]+y[1]) % 2))


def quaternion():
    # i^a j^b, i^4=1, j^2=i^2, j i j^{-1}=i^{-1}.
    elements = list(itertools.product(range(4), range(2)))
    return table(elements, lambda x,y: ((x[0]+(-1)**x[1]*y[0]+2*x[1]*y[1]) % 4, (x[1]+y[1]) % 2))


def alternating4():
    elements = [p for p in itertools.permutations(range(4))
                if sum(p[i] > p[j] for i in range(4) for j in range(i+1,4)) % 2 == 0]
    return table(elements, lambda p,q: tuple(p[q[i]] for i in range(4)))


def dicyclic(m):
    # a^(2m)=1, b^2=a^m, b a b^{-1}=a^{-1}; group order 4m.
    elements = list(itertools.product(range(2*m), range(2)))
    return table(elements, lambda x,y: ((x[0]+(-1)**x[1]*y[0]+m*x[1]*y[1]) % (2*m),
                                      (x[1]+y[1]) % 2))


def groups(n):
    if not 2 <= n <= 13:
        raise ValueError('Complete group catalogue is implemented only for orders 2..13')
    result = [(f'C{n}', abelian(n))]
    if n == 4: result += [('C2xC2', abelian(2,2))]
    if n == 6: result += [('S3', dihedral(3))]
    if n == 8:
        result += [('C4xC2', abelian(4,2)), ('C2xC2xC2', abelian(2,2,2)),
                   ('D8', dihedral(4)), ('Q8', quaternion())]
    if n == 9: result += [('C3xC3', abelian(3,3))]
    if n == 10: result += [('D10', dihedral(5))]
    if n == 12:
        result += [('C6xC2', abelian(6,2)), ('D12', dihedral(6)),
                   ('A4', alternating4()), ('Dic3', dicyclic(3))]
    return result


def validate_group(t):
    n = len(t)
    assert t[0] == list(range(n)) and [row[0] for row in t] == list(range(n))
    assert all(sorted(row) == list(range(n)) for row in t)
    assert all(t[t[a][b]][c] == t[a][t[b][c]] for a in range(n) for b in range(n) for c in range(n))
    return [next(b for b in range(n) if t[a][b] == t[b][a] == 0) for a in range(n)]


def graph6(n, edges):
    bits = [int((i,j) in edges) for j in range(1,n) for i in range(j)]
    bits += [0]*((-len(bits)) % 6)
    return chr(n+63)+''.join(chr(63+sum(bits[k+i] << (5-i) for i in range(6))) for k in range(0,len(bits),6))


def presentations(n, name, t):
    inverse = validate_group(t)
    unseen = set(range(1,n)); orbits = []
    while unseen:
        a = min(unseen); orbit = {a,inverse[a]}
        orbits.append(orbit); unseen -= orbit
    for mask in range(1,1 << len(orbits)):
        S = sorted(set().union(*(orbit for i,orbit in enumerate(orbits) if mask >> i & 1)))
        reached = {0}; frontier = [0]
        while frontier:
            x = frontier.pop()
            for s in S:
                y = t[x][s]
                if y not in reached: reached.add(y); frontier.append(y)
        if len(reached) != n: continue
        edges = {tuple(sorted((x,t[x][s]))) for x in range(n) for s in S}
        yield dict(n=n, group=name, generators=S, graph6=graph6(n,edges))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=10, choices=range(2,14))
    parser.add_argument('--labelg', default='nauty/labelg')
    parser.add_argument('--output', default='qlc-cayley-counts10.json')
    args = parser.parse_args()
    records = []; tables = {}
    for n in range(2,args.max_n+1):
        for name,t in groups(n):
            tables[name] = t
            records.extend(presentations(n,name,t))
    proc = subprocess.run([args.labelg,'-q'], input='\n'.join(r['graph6'] for r in records)+'\n',
                          text=True, capture_output=True, check=True)
    labels = proc.stdout.splitlines()
    assert len(labels) == len(records)
    for r,label in zip(records,labels): r['canonical_graph6'] = label
    abelian_groups = {name for name,t in tables.items()
                      if all(t[a][b] == t[b][a]
                             for a in range(len(t)) for b in range(len(t)))}
    rows = []
    for n in range(2,args.max_n+1):
        subset = [r for r in records if r['n'] == n]
        cyclic = {r['canonical_graph6'] for r in subset if r['group'] == f'C{n}'}
        all_graphs = {r['canonical_graph6'] for r in subset}
        abelian_graphs = {r['canonical_graph6'] for r in subset
                          if r['group'] in abelian_groups}
        nonabelian_only = all_graphs - abelian_graphs
        rows.append(dict(n=n, groups=len(groups(n)), cyclic_graphs=len(cyclic),
                         cayley_graphs=len(all_graphs), presentations=len(subset),
                         abelian_cayley_graphs=len(abelian_graphs),
                         nonabelian_only_cayley_graphs=len(nonabelian_only),
                         nonabelian_only_graph6=sorted(nonabelian_only)))
    Path(args.output).write_text(json.dumps(dict(
        scope='Connected simple undirected graphs, up to graph isomorphism across all groups of each order.',
        method='All inverse-closed generating subsets of every group of orders 2..13; nauty labelg canonicalisation.',
        nonabelian_only_definition='Graph isomorphism classes with no Cayley presentation over any abelian group.',
        group_multiplication_tables=tables, rows=rows, presentations=records), indent=2)+'\n')
    print(json.dumps(rows,indent=2))


if __name__ == '__main__':
    main()
