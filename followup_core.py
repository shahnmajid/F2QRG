"""Full alpha dimension from the oriented triangle cover, without d-star counting."""

def full_dimension(N, with_star=False):
    """Count components of D(G) via a parity disjoint-set on unoriented edges.

    For x<y<z, the cyclic orientation has xy and yz ascending, xz
    descending. Two parity joins encode that triangle and its reverse.
    A consistent component lifts to two components of D(G); an inconsistent
    component lifts to one. Edges in no triangle are never activated.
    """
    n=len(N)
    parent=list(range(n*n)); size=[1]*(n*n)
    parity=[0]*(n*n); twisted=[False]*(n*n); active=set()
    def find(a):
        if parent[a]!=a:
            p=parent[a]
            root,offset=find(p)
            parity[a]^=offset
            parent[a]=root
        return parent[a],parity[a]
    def join(a,b,offset):
        ra,pa=find(a); rb,pb=find(b)
        if ra==rb:
            if pa^pb^offset: twisted[ra]=True
            return
        if size[ra]<size[rb]: ra,rb=rb,ra
        parent[rb]=ra
        parity[rb]=pa^pb^offset
        size[ra]+=size[rb]
        twisted[ra]=twisted[ra] or twisted[rb]
    for x in range(n):
        for y in range(x+1,n):
            if not N[x]>>y&1: continue
            zs=(N[x]&N[y])&~((1<<(y+1))-1)
            while zs:
                bit=zs&-zs;zs^=bit;z=bit.bit_length()-1
                xy,yz,xz=x*n+y,y*n+z,x*n+z
                active.update((xy,yz,xz))
                join(xy,yz,0);join(yz,xz,1)
    roots={find(a)[0] for a in active}
    d = sum(1 if twisted[r] else 2 for r in roots)
    return (d,len(roots)) if with_star else d
