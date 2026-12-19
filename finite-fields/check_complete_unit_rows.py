#!/usr/bin/env python3
"""Exhaustive unit-metric K_n braidings by a free first row over finite fields.

No star, symmetry, invertibility or uniformity assumption is imposed.
Metric compatibility gives L_xyz=r_yz-delta_xz. Write
H_a=sum_{j!=a}r_ja-(n-1). Its remaining equations are
 r_da-1=(H_a-1)(r_ad-1),
 r_dc=r_ad*(n-2+H_c-r_ac)  (a,c,d distinct).
H_a cannot equal 1: the first equation would give r_da=1 for all d,
and hence H_a=0. For x_c=r_0c and S=sum(x_c), these imply
 H_0-1=1/(S-n), r_c0=1+(H_0-1)(x_c-1),
 [1-S+x_c]H_c=x_c+(S-x_c)(n-2-x_c)-(n-1).
If 1-S+x_c=0, the right-hand side is -1, which is impossible.
Enumerate every first row, reconstruct
the remaining entries, and check every reduced equation. Every surviving
assignment is also checked against the independent original tensor code.
"""
import argparse
import itertools as it
import json
from pathlib import Path
import time
from qlc_finite_fields import Field, Calculus, analyse_sigma


def enumerate_complete(n, p, timeout=0):
    if n < 5 or timeout < 0:
        raise ValueError('This reduction requires n>=5 and a nonnegative timeout')
    f = Field(p)
    assert f.degree == 1
    calc = Calculus(n, list(it.combinations(range(n), 2)), f)
    metric = {e: 1 for e in calc.arrows}
    triples = list(it.permutations(range(n), 3))
    pairs = list(it.permutations(range(n), 2))
    tested = reconstructed = 0
    families = []
    start = time.monotonic()
    for row in it.product(range(p), repeat=n-1):
        if timeout and tested % 1024 == 0 and time.monotonic()-start >= timeout:
            break
        tested += 1
        s = sum(row) % p
        if (s-n) % p == 0:
            continue
        t0 = f.inv[(s-n) % p]
        h0 = (t0+1) % p
        choices = []
        for x in row:
            den = (1-s+x) % p
            rhs = (x+(s-x)*(n-2-x)-(n-1)) % p
            if den:
                h = rhs*f.inv[den] % p
                if h == 1:
                    break
                choices.append([h])
            else:
                assert rhs == p-1
                break
        else:
            for rest in it.product(*choices):
                reconstructed += 1
                h = (h0,) + rest
                r = [[0]*n for _ in range(n)]
                for c in range(1, n):
                    r[0][c] = row[c-1]
                    r[c][0] = (1+t0*(row[c-1]-1)) % p
                    for d in range(1, n):
                        if d != c:
                            r[d][c] = row[d-1]*(n-2+h[c]-row[c-1]) % p
                if any((sum(r[j][a] for j in range(n) if j != a)-(n-1)-h[a]) % p for a in range(n)):
                    continue
                if any((r[d][a]-1-(h[a]-1)*(r[a][d]-1)) % p for a,d in pairs):
                    continue
                if any((r[d][c]-r[a][d]*(n-2+h[c]-r[a][c])) % p for a,c,d in triples):
                    continue
                values = [(r[y][z]-int(x == z)) % p for x,y,z in calc.paths]
                calc.validate(metric, values, [0]*len(calc.alpha_edges))
                families.append(analyse_sigma(calc, metric, values))
    return {"n": n, "field": p, "complete": tested == p**(n-1),
            "method": "exhaustive complete-graph first-row reduction; no star restriction",
            "first_rows": tested, "reconstructed": reconstructed,
            "braidings": len(families),
            "QLCs": sum(x["QLCs"] for x in families),
            "star_braidings": sum(x["sigma_star_preserving"] for x in families),
            "star_QLCs": sum(x["star_QLCs"] for x in families),
            "families": families, "seconds": time.monotonic()-start}


def enumerate_complete_extension(n, q, timeout=0):
    """The same exhaustive reduction using field arithmetic, including F25."""
    if n < 5 or timeout < 0:
        raise ValueError('This reduction requires n>=5 and a nonnegative timeout')
    f=Field(q);p=f.p
    add=f.add;mul=f.mul;neg=f.neg;inv=f.inv
    minus=lambda a,b:add[a][neg[b]]
    calc=Calculus(n,list(it.combinations(range(n),2)),f)
    metric={e:1 for e in calc.arrows}
    pairs=list(it.permutations(range(n),2));triples=list(it.permutations(range(n),3))
    families=[];tested=reconstructed=0;start=time.monotonic()
    for row in it.product(range(q),repeat=n-1):
        if timeout and tested % 1024 == 0 and time.monotonic()-start >= timeout:
            break
        tested+=1;s=f.total(row);den=minus(s,n%p)
        if not den:continue
        t0=inv[den];h=[add[t0][1]]
        for x in row:
            den=add[minus(1,s)][x]
            if not den:break  # The right-hand side would be -1.
            rhs=minus(add[x][mul[minus(s,x)][minus((n-2)%p,x)]],(n-1)%p)
            hc=mul[rhs][inv[den]]
            if hc==1:break
            h.append(hc)
        else:
            reconstructed+=1;r=[[0]*n for _ in range(n)]
            for c in range(1,n):
                r[0][c]=row[c-1]
                r[c][0]=add[1][mul[t0][minus(row[c-1],1)]]
                factor=minus(add[(n-2)%p][h[c]],row[c-1])
                for d in range(1,n):
                    if d!=c:r[d][c]=mul[row[d-1]][factor]
            if any(minus(f.total(r[j][a] for j in range(n) if j!=a),(n-1)%p)!=h[a] for a in range(n)):continue
            if any(minus(r[d][a],1)!=mul[minus(h[a],1)][minus(r[a][d],1)] for a,d in pairs):continue
            if any(r[d][c]!=mul[r[a][d]][minus(add[(n-2)%p][h[c]],r[a][c])] for a,c,d in triples):continue
            values=[minus(r[y][z],int(x==z)) for x,y,z in calc.paths]
            calc.validate(metric,values,[0]*len(calc.alpha_edges))
            families.append(analyse_sigma(calc,metric,values))
    return dict(n=n,field=q,complete=tested==q**(n-1),method='exhaustive complete-graph first-row reduction using exact field arithmetic; no star restriction',first_rows=tested,reconstructed=reconstructed,families=families,braidings=len(families),QLCs=sum(x['QLCs'] for x in families),star_braidings=sum(x['sigma_star_preserving'] for x in families),star_QLCs=sum(x['star_QLCs'] for x in families),seconds=time.monotonic()-start)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=5)
    ap.add_argument("--field", type=int, required=True)
    ap.add_argument("--timeout", type=float, default=0, help="Seconds; 0 means unlimited (default)")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if args.n < 5 or args.timeout < 0:ap.error('Use n>=5 and a nonnegative timeout')
    result = (enumerate_complete_extension if Field(args.field).degree==2 else enumerate_complete)(args.n, args.field, args.timeout)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k != "families"}), flush=True)
