"""Graph-only QLC counting primitives over F_2 (no solver dependencies)."""

def adjacency(code, n):
    values = [c-63 for c in code[1:].rstrip(b'\r\n')]
    N = [0]*n
    k = 0
    for j in range(1,n):
        for i in range(j):
            if values[k//6] & (32 >> (k%6)):
                N[i] |= 1 << j
                N[j] |= 1 << i
            k += 1
    return N


def dimensions(N):
    n = len(N)
    parent = list(range(n*n)); star = list(range(n*n))
    active = set(); undirected = set()
    def find(p,a):
        while p[a] != a:
            p[a] = p[p[a]]; a = p[a]
        return a
    def join(p,a,b):
        p[find(p,a)] = find(p,b)
    for x in range(n):
        for y in range(x+1,n):
            if not N[x] >> y & 1: continue
            zs = (N[x]&N[y]) >> (y+1)
            while zs:
                bit = zs & -zs; z = bit.bit_length()+y; zs ^= bit
                xy,yz,zx = x*n+y,y*n+z,z*n+x
                yx,xz,zy = y*n+x,x*n+z,z*n+y
                active.update((xy,yz,zx,yx,xz,zy))
                undirected.update((xy,yz,xz))
                join(parent,xy,yz);join(parent,yz,zx)
                join(parent,yx,xz);join(parent,xz,zy)
                join(star,xy,yz);join(star,yz,xz)
    return len({find(parent,e) for e in active}),len({find(star,e) for e in undirected})



def flat_sigma1(N):
    """Assumes the even-common-neighbour condition for sigma_1."""
    n = len(N)
    neighbours = [[v for v in range(n) if N[x] >> v & 1] for x in range(n)]
    for x in range(n):
        for y in neighbours[x]:
            for b in range(n):
                block = N[x] & N[b]
                if block.bit_count() < 2:
                    continue
                middle = [v for v in neighbours[x] if block >> v & 1]
                for c in neighbours[b]:
                    first = None
                    for v in middle:
                        coefficient = int(v == y) ^ ((1 ^ int(v == c)) & (
                            ((N[v] & N[y] & N[c]).bit_count() & 1) ^ ((N[x] >> c) & 1)))
                        if first is None:
                            first = coefficient
                        elif coefficient != first:
                            return False
    return True


COUNT_FIELDS = ('graphs', 'graphs_QLC', 'braidings', 'QLCs', 'flat_QLCs',
                'star_QLCs', 'flat_star_QLCs', 'sigma0_graphs',
                'sigma1_graphs', 'both_braidings_graphs')


def add_graph(totals, N):
    parity = [v.bit_count() & 1 for v in N]
    q0 = not any(parity)
    # A^2 diagonal commutes with A, so q1 on a connected graph forces
    # all degree parities equal. This rejects mixed parity cheaply.
    q1 = (q0 or all(parity)) and all(
        not ((N[x] & N[z]).bit_count() & 1)
        for x in range(len(N)) for z in range(x+1, len(N)))
    totals['graphs'] += 1
    if not (q0 or q1):
        return
    d, ds = dimensions(N)
    branches = int(q0) + int(q1)
    totals['graphs_QLC'] += 1
    totals['braidings'] += branches
    totals['QLCs'] += branches * (1 << d)
    totals['star_QLCs'] += branches * (1 << ds)
    totals['sigma0_graphs'] += int(q0)
    totals['sigma1_graphs'] += int(q1)
    totals['both_braidings_graphs'] += int(q0 and q1)
    flat0 = q0 and all(v.bit_count() == 2 for v in N)
    flat1 = q1 and flat_sigma1(N)
    total_flat = int(flat0) + int(flat1)
    totals['flat_star_QLCs'] += total_flat
    totals['flat_QLCs'] += total_flat + (2 if flat0 and len(N) == 3 else 0)
