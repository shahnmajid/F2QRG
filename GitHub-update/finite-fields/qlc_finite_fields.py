#!/usr/bin/env python3
"""Small-graph QLC enumeration over prime fields, F4, F9 and F25.

No F2 graph-classification assumptions. Solve the sigma metric equations,
then obtain alpha and star-alpha spaces by exact linear algebra. See README.md.
"""
from __future__ import annotations

import argparse
import csv
import itertools as it
import json
import math
import os
from pathlib import Path
import sys
import time

import z3

VERSION = 1


class Field:
    def __init__(self, q, involution="auto"):
        if q not in (4, 9, 25) and (q < 2 or any(q % d == 0 for d in range(2, math.isqrt(q)+1))):
            raise ValueError("Use a prime field or F4/F9/F25")
        if q > 31:
            raise ValueError("This small-field implementation supports orders at most 31")
        self.q = q
        self.p = {4:2, 9:3, 25:5}.get(q,q)
        self.degree = 2 if q in (4, 9, 25) else 1
        # Enough bits for intermediate products before modular reduction.
        self.width = {4:3, 9:4, 25:6}.get(q,max(2, max((q-1)**2,2*(q-1),q).bit_length()))
        self.frobenius = self.degree == 2 and involution != "identity"
        if involution == "frobenius" and self.degree == 1:
            raise ValueError("Nontrivial conjugation requires F4, F9 or F25")
        p = self.p
        def add(a, b):
            return (a+b) % p if self.degree == 1 else (a%p+b%p)%p + p*((a//p+b//p)%p)
        def mul(a, b):
            if self.degree == 1:
                return a*b % p
            a0, a1, b0, b1 = a%p, a//p, b%p, b//p
            # F4: w^2=w+1. F9 and F25: w^2=2, a nonsquare in F3/F5.
            return ((a0*b0 + (1 if p == 2 else 2)*a1*b1) % p
                    + p*((a0*b1+a1*b0+(a1*b1 if p == 2 else 0)) % p))
        self.add = [[add(a,b) for b in range(q)] for a in range(q)]
        self.mul = [[mul(a,b) for b in range(q)] for a in range(q)]
        self.neg = [next(b for b in range(q) if add(a,b)==0) for a in range(q)]
        self.inv = [0] + [next(b for b in range(1,q) if mul(a,b)==1) for a in range(1,q)]
        self.bar = [self.power(a,p) if self.frobenius else a for a in range(q)]

    def power(self, a, n):
        out = 1
        for _ in range(n):
            out = self.mul[out][a]
        return out

    def total(self, values):
        out = 0
        for v in values:
            out = self.add[out][v]
        return out

    def zadd(self, a, b):
        if self.q == 4:
            return a ^ b
        if self.degree == 2:
            p = self.p
            return z3.URem(z3.URem(a,p)+z3.URem(b,p),p) + p*z3.URem(z3.UDiv(a,p)+z3.UDiv(b,p),p)
        return z3.URem(a+b, self.p)

    def zmul(self, a, b):
        if self.degree == 1:
            return z3.URem(a*b, self.p)
        if self.q == 4:
            a0, a1, b0, b1 = a & 1, z3.LShR(a,1), b & 1, z3.LShR(b,1)
            return ((a0 & b0) ^ (a1 & b1)) | (((a0 & b1) ^ (a1 & b0) ^ (a1 & b1)) << 1)
        p = self.p
        a0, a1, b0, b1 = z3.URem(a,p), z3.UDiv(a,p), z3.URem(b,p), z3.UDiv(b,p)
        return z3.URem(a0*b0+2*a1*b1,p) + p*z3.URem(a0*b1+a1*b0,p)

    def description(self):
        return {"order": self.q, "characteristic": self.p,
                "encoding": "a+p*b represents a+b*w" if self.degree == 2 else "integers modulo p",
                "polynomial": {4:"w^2+w+1",9:"w^2+1",25:"w^2-2"}.get(self.q),
                "conjugation": "a -> a^p" if self.frobenius else "identity"}

    def zbar(self, a):
        if not self.frobenius:
            return a
        if self.q == 4:
            return a ^ z3.LShR(a,1)
        p = self.p
        return z3.URem(a,p) + p*z3.URem(p-z3.UDiv(a,p),p)


def accum(f, out, key, value):
    value = f.add[out.get(key,0)][value]
    if value:
        out[key] = value
    else:
        out.pop(key, None)


class Polynomials:
    def __init__(self, field):
        self.f = field

    def add(self, a, b):
        out = dict(a)
        for m,c in b.items():
            accum(self.f, out, m,c)
        return out

    def scale(self, a, c):
        return {m:self.f.mul[c][v] for m,v in a.items() if self.f.mul[c][v]}

    def mul(self, a, b):
        out = {}
        for m,c in a.items():
            for n,d in b.items():
                # Repeated powers must NOT be collapsed as in a Boolean solver.
                accum(self.f, out, tuple(sorted(m+n)), self.f.mul[c][d])
        return out

    def substitute(self, poly, i, expr):
        out = {}
        for mon,c in poly.items():
            term = {():c}
            for v in mon:
                term = self.mul(term, expr if v == i else {(v,):1})
            out = self.add(out,term)
        return out

    def evaluate(self, poly, values):
        terms = []
        for m,c in poly.items():
            for i in m:
                c = self.f.mul[c][values[i]]
            terms.append(c)
        return self.f.total(terms)

    def reduce_linear(self, equations):
        equations = [e for e in equations if e]
        eliminated = []
        while True:
            # Linear combinations of quadratic equations often cancel their
            # quadratic parts and expose the endpoint constraints. This is
            # ordinary row reduction on monomials, not a symmetry assumption.
            pivots = {}
            for original in equations:
                e = dict(original)
                while e:
                    mon = max(e,key=lambda m:(len(m),m))
                    if mon not in pivots:
                        pivots[mon] = self.scale(e,self.f.inv[e[mon]])
                        break
                    e = self.add(e,self.scale(pivots[mon],self.f.neg[e[mon]]))
            equations = list(pivots.values())
            if any(set(e) == {()} for e in equations):
                return [{():1}], eliminated
            linear = [e for e in equations if max(map(len,e)) == 1]
            if not linear:
                return equations, eliminated
            eq = min(linear,key=len)
            i = min(m[0] for m in eq if m)
            expr = self.scale({m:c for m,c in eq.items() if m != (i,)},
                              self.f.neg[self.f.inv[eq[(i,)]]])
            eliminated.append((i,expr))
            equations = [self.substitute(e,i,expr) for e in equations]
            equations = list({tuple(sorted(e.items())):e for e in equations if e}.values())


def kernel(f, rows, columns):
    """Basis of a homogeneous kernel over f, including the zero-column case."""
    mat = [list(r) for r in rows if any(r)]
    pivot_columns = []
    row = 0
    for c in range(columns):
        pivot = next((j for j in range(row,len(mat)) if mat[j][c]),None)
        if pivot is None:
            continue
        mat[row],mat[pivot] = mat[pivot],mat[row]
        factor = f.inv[mat[row][c]]
        mat[row] = [f.mul[factor][a] for a in mat[row]]
        for j in range(len(mat)):
            if j != row and mat[j][c]:
                factor = f.neg[mat[j][c]]
                mat[j] = [f.add[a][f.mul[factor][b]] for a,b in zip(mat[j],mat[row])]
        pivot_columns.append(c)
        row += 1
    basis = []
    for c in range(columns):
        if c not in pivot_columns:
            v = [0]*columns
            v[c] = 1
            for j,pivot in enumerate(pivot_columns):
                v[pivot] = f.neg[mat[j][c]]
            basis.append(v)
    return basis


def vectors(f, basis, columns):
    for coefficients in it.product(range(f.q),repeat=len(basis)):
        yield [f.total(f.mul[c][v[j]] for c,v in zip(coefficients,basis)) for j in range(columns)]


class Calculus:
    def __init__(self, n, edges, field):
        self.n, self.edges, self.f = n, tuple(sorted(tuple(sorted(e)) for e in edges)), field
        self.neighbors = [tuple(y for y in range(n) if tuple(sorted((x,y))) in self.edges) for x in range(n)]
        self.arrows = [(x,y) for x in range(n) for y in self.neighbors[x]]
        self.paths = [(x,y,z) for x,y in self.arrows for z in self.neighbors[y]]
        self.blocks = {}
        for x,y,z in self.paths:
            self.blocks.setdefault((x,z),[]).append((x,y,z))
        self.path_index = {p:i for i,p in enumerate(self.paths)}
        self.alpha_edges = [e for e in self.arrows if e in self.blocks]
        self.p = Polynomials(field)

    def sigma_symbolic(self, path):
        out = {p:{(self.path_index[path],):1} for p in self.blocks[path[::2]]}
        out[path] = self.p.add(out[path],{():self.f.neg[1]})
        return out

    def sigma_equations(self, metric):
        # theta*g - sigma_12 sigma_23(g*theta) = 0.
        eqs = {}
        def put(path,poly):
            eqs[path] = self.p.add(eqs.get(path,{}),poly)
        for (a,b),g in metric.items():
            for x in self.neighbors[a]:
                put((x,a,b,a),{():g})
            for d in self.neighbors[a]:
                for (bb,c,dd),v in self.sigma_symbolic((b,a,d)).items():
                    for (aa,u,cc),w in self.sigma_symbolic((a,bb,c)).items():
                        put((aa,u,cc,dd),self.p.scale(self.p.mul(v,w),self.f.neg[g]))
        return [e for e in eqs.values() if e]

    def sigma(self, path, values):
        out = {p:values[self.path_index[path]] for p in self.blocks[path[::2]]}
        accum(self.f,out,path,self.f.neg[1])
        return {p:c for p,c in out.items() if c}

    def sigma_properties(self, values):
        f = self.f
        invertible = True
        star = True
        for block in self.blocks.values():
            # determinant(-I + 1 lambda^T) nonzero iff sum(lambda) != 1.
            invertible &= f.total(values[self.path_index[p]] for p in block) != 1
            for path in block:
                out = {}
                for p,c in self.sigma(path,values).items():
                    for r,d in self.sigma(p[::-1],values).items():
                        accum(f,out,r[::-1],f.mul[c][f.bar[d]])
                star &= out == {path:1}
        return bool(invertible),bool(star)

    def alpha_matrix(self, metric, values):
        f = self.f
        k = len(self.alpha_edges)
        idx = {e:i for i,e in enumerate(self.alpha_edges)}
        rows = {}
        def put(path,edge,c):
            row = rows.setdefault(path,[0]*k)
            row[idx[edge]] = f.add[row[idx[edge]]][c]
        for (x,y),g in metric.items():
            for path in self.blocks.get((x,y),[]):
                put(path+(x,),(x,y),g)
            for (yy,z,xx) in self.blocks.get((y,x),[]):
                for path,c in self.sigma((x,y,z),values).items():
                    put(path+(xx,),(y,x),f.mul[g][c])
        return list(rows.values())

    def star_alpha_basis(self, basis, values):
        """Semilinear star constraints over the fixed prime field if needed.

        Returned vectors always use the original alpha coordinates. Their
        linear-combination coefficient field is explicitly returned as well.
        """
        f = self.f
        coefficient_field = Field(f.p) if f.frobenius else f
        seed = []
        for v in basis:
            for b in ([1,f.p] if f.frobenius else [1]):
                seed.append([f.mul[b][a] for a in v])
        idx = {e:i for i,e in enumerate(self.alpha_edges)}
        columns = []
        for v in seed:
            defects = []
            for x,y in self.alpha_edges:
                factor = f.add[f.neg[1]][f.total(values[self.path_index[p]] for p in self.blocks[(y,x)])]
                defect = f.add[v[idx[(y,x)]]][f.mul[factor][f.bar[v[idx[(x,y)]]]]]
                defects.extend([defect%f.p,defect//f.p] if f.frobenius else [defect])
            columns.append(defects)
        rows = list(map(list,zip(*columns))) if columns else []
        coefficients = kernel(coefficient_field,rows,len(seed))
        answer = [[f.total(f.mul[c][v[j]] for c,v in zip(cs,seed)) for j in range(len(idx))] for cs in coefficients]
        return coefficient_field,answer

    def connection(self, values, alpha):
        f = self.f
        amap = dict(zip(self.alpha_edges,alpha))
        out = {}
        for x,y in self.arrows:
            terms = {}
            for p in self.neighbors[x]:
                accum(f,terms,(p,x,y),1)
            for z in self.neighbors[y]:
                for path,c in self.sigma((x,y,z),values).items():
                    accum(f,terms,path,f.neg[c])
            for path in self.blocks.get((x,y),[]):
                accum(f,terms,path,amap.get((x,y),0))
            out[(x,y)] = terms
        return out

    def reduce(self, terms):
        # Pivot = largest intermediate vertex. Subtract its coefficient
        # from every other path in that endpoint block (and fixed last leg).
        out = dict(terms)
        for path in list(terms):
            x,y,z,*tail = path
            if path[:3] == self.blocks[(x,z)][-1]:
                c = out.pop(path,0)
                for p in self.blocks[(x,z)][:-1]:
                    accum(self.f,out,p+tuple(tail),self.f.neg[c])
        return {p:c for p,c in out.items() if c}

    def curvature(self, connection):
        f = self.f
        out = {}
        for edge,terms in connection.items():
            raw = {}
            for (x,y,z),c in terms.items():
                for u in self.neighbors[x]:
                    accum(f,raw,(u,x,y,z),c)
                # The second term of d(omega_xy) ends at z' and must
                # meet the start y of omega_yz: no loops => zero.
                for (a,b,d),v in connection[(y,z)].items():
                    if a == y:
                        accum(f,raw,(x,y,b,d),f.neg[f.mul[c][v]])
            reduced = self.reduce(raw)
            if reduced:
                out[edge] = reduced
        return out

    def validate(self, metric, values, alpha):
        """Direct tensor expansion, independent of metric polynomial construction."""
        f = self.f
        conn = self.connection(values,alpha)
        for (x,y),terms in conn.items():
            torsion = dict(terms)
            for p in self.neighbors[x]:
                accum(f,torsion,(p,x,y),f.neg[1])
            for z in self.neighbors[y]:
                accum(f,torsion,(x,y,z),f.neg[1])
            assert not self.reduce(torsion), ("torsion",x,y)
        metric_derivative = {}
        for (x,y),g in metric.items():
            for path,c in conn[(x,y)].items():
                if path[-1] == y:
                    accum(f,metric_derivative,path+(x,),f.mul[g][c])
            for (a,b,c),v in conn[(y,x)].items():
                if a == y:
                    for path,w in self.sigma((x,y,b),values).items():
                        accum(f,metric_derivative,path+(c,),f.mul[g][f.mul[v][w]])
        assert not metric_derivative, ("metric",metric_derivative)


def graphs(n, name=None):
    if name:
        if name == f"K{n}":
            yield list(it.combinations(range(n),2))
        elif name == f"C{n}" and n >= 3:
            yield sorted({tuple(sorted((x,(x+1)%n))) for x in range(n)})
        elif name == f"P{n}":
            yield [(x,x+1) for x in range(n-1)]
        else:
            raise ValueError("Named graphs: K<n>, C<n>, P<n>")
        return
    if n in (6,7,8):
        # Bundled catalogues contain every connected graph, including those
        # with no QLC. Orders 7 and 8 are generated with nauty geng -cq.
        catalogue = json.loads(Path(__file__).with_name(f"graphs{n}.json").read_text())
        if catalogue["n"] != n or len(catalogue["graphs"]) != {6:112,7:853,8:11117}[n]:
            raise ValueError(f"Invalid {n}-vertex graph catalogue")
        for record in catalogue["graphs"]:
            yield record["edges"]
        return
    if n > 8:
        raise ValueError("All-graph generation is limited to n<=8; use --graph for a named larger graph")
    pairs = list(it.combinations(range(n),2))
    seen = set()
    for mask in range(1 << len(pairs)):
        edges = {e for i,e in enumerate(pairs) if mask >> i & 1}
        reached = {0}
        while True:
            more = reached | {b for a,b in edges if a in reached} | {a for a,b in edges if b in reached}
            if more == reached:
                break
            reached = more
        if len(reached) != n:
            continue
        key = min(tuple(int(tuple(sorted((perm[a],perm[b]))) in edges) for a,b in pairs)
                  for perm in it.permutations(range(n)))
        if key not in seen:
            seen.add(key)
            yield [e for e,v in zip(pairs,key) if v]


def metrics(calc, mode, reality, normalise):
    f = calc.f
    choices = [a for a in range(1,f.q) if reality == "any" or f.bar[a] == a]
    coords = calc.arrows if mode == "directed" else calc.edges
    if mode == "unit":
        yield dict.fromkeys(calc.arrows,1)
        return
    for values in it.product(*([([1] if normalise else choices)] + [choices]*(len(coords)-1))):
        weights = dict(zip(coords,values))
        yield {e:weights[e if mode == "directed" else tuple(sorted(e))] for e in calc.arrows}


def sigma_solutions(calc, metric, timeout, max_braidings, star_only=False):
    """Yield (values,status); final values=None gives an explicit completion status."""
    if (star_only and calc.f.frobenius and calc.n>=5
            and len(calc.edges)==calc.n*(calc.n-1)//2 and all(v==1 for v in metric.values())):
        # Complete-graph fixed-field descent, proved in
        # complete-graph-fixed-field-20261213.txt. No symmetry ansatz.
        base=Calculus(calc.n,calc.edges,Field(calc.f.p))
        for values,status in sigma_solutions(base,metric,timeout,max_braidings,star_only=True):
            if values is not None:
                assert calc.sigma_properties(values)[1]
                calc.validate(metric,values,[0]*len(calc.alpha_edges))
            yield values,status
        return
    start = time.monotonic()
    equations, eliminated = calc.p.reduce_linear(calc.sigma_equations(metric))
    removed = {i for i,_ in eliminated}
    free = [i for i in range(len(calc.paths)) if i not in removed]
    variables = {i:z3.BitVec(f"l{i}",calc.f.width) for i in free}
    solver = z3.Solver()
    for v in variables.values():
        solver.add(z3.ULT(v,calc.f.q))
    for poly in equations:
        expr = z3.BitVecVal(0,calc.f.width)
        for mon,c in poly.items():
            term = z3.BitVecVal(c,calc.f.width)
            for i in mon:
                term = calc.f.zmul(term,variables[i])
            expr = calc.f.zadd(expr,term)
        solver.add(expr == 0)
    if star_only:
        # Recover all lambda expressions after metric linear elimination.
        expressions=dict(variables)
        f=calc.f
        for i,poly in reversed(eliminated):
            value=z3.BitVecVal(0,f.width)
            for mon,c in poly.items():
                term=z3.BitVecVal(c,f.width)
                for j in mon:term=f.zmul(term,expressions[j])
                value=f.zadd(value,term)
            expressions[i]=value
        # (-I+1 bar(mu)^T)(-I+1 lambda^T)=I on reversed blocks.
        for block in calc.blocks.values():
            reverse=[f.zbar(expressions[calc.path_index[path[::-1]]]) for path in block]
            total=z3.BitVecVal(f.neg[1],f.width)
            for value in reverse:total=f.zadd(total,value)
            for path,value in zip(block,reverse):
                lam=expressions[calc.path_index[path]]
                solver.add(f.zadd(f.zmul(total,lam),f.zmul(z3.BitVecVal(f.neg[1],f.width),value))==0)
    count = 0
    while True:
        if timeout:
            remaining = timeout-(time.monotonic()-start)
            if remaining <= 0:
                yield None,"timeout"
                return
            solver.set(timeout=max(1,int(remaining*1000)))
        answer = solver.check()
        if answer == z3.unsat:
            yield None,"complete"
            return
        if answer != z3.sat:
            yield None,"solver_unknown: " + solver.reason_unknown()
            return
        if max_braidings and count >= max_braidings:
            yield None,"braiding_limit"
            return
        model = solver.model()
        values = {i:model.eval(v,model_completion=True).as_long() for i,v in variables.items()}
        for i,expr in reversed(eliminated):
            values[i] = calc.p.evaluate(expr,values)
        values = [values[i] for i in range(len(calc.paths))]
        assert all(calc.p.evaluate(e,values) == 0 for e in calc.sigma_equations(metric))
        if star_only:assert calc.sigma_properties(values)[1]
        yield values,"solution"
        count += 1
        solver.add(z3.Or([v != values[i] for i,v in variables.items()]))


def analyse_sigma(calc, metric, values, curvature=False, max_alpha=100000):
    f = calc.f
    basis = kernel(f,calc.alpha_matrix(metric,values),len(calc.alpha_edges))
    invertible,star = calc.sigma_properties(values)
    fixed,sbasis = calc.star_alpha_basis(basis,values)
    # Verify the full tensor metric equation on a spanning set.
    for a in [[0]*len(calc.alpha_edges)] + basis:
        calc.validate(metric,values,a)
    count = f.q**len(basis)
    record = {"lambda":values,"invertible_sigma":invertible,"sigma_star_preserving":star,
              "alpha_basis":basis,"alpha_dimension":len(basis),"QLCs":count,
              "star_alpha_coefficient_field":fixed.q,
              "star_alpha_basis":sbasis if star else None,
              "star_alpha_dimension":len(sbasis) if star else None,
              "star_QLCs":fixed.q**len(sbasis) if star else 0,
              "flat_QLCs":None,"flat_star_QLCs":None,
              "curvature_complete":False}
    if curvature and count <= max_alpha:
        flat = flat_star = 0
        star_set = {tuple(a) for a in vectors_with_coefficients(f,fixed,sbasis,len(calc.alpha_edges))} if star else set()
        for alpha in vectors(f,basis,len(calc.alpha_edges)):
            if not calc.curvature(calc.connection(values,alpha)):
                flat += 1
                flat_star += tuple(alpha) in star_set
        record.update(flat_QLCs=flat,flat_star_QLCs=flat_star,curvature_complete=True)
    return record


def vectors_with_coefficients(f, coefficient_field, basis, columns):
    for cs in it.product(range(coefficient_field.q),repeat=len(basis)):
        yield [f.total(f.mul[c][v[j]] for c,v in zip(cs,basis)) for j in range(columns)]


def read_results(path):
    """Ignore an interrupted final line. Earlier corrupt lines are errors."""
    if not path.exists():
        return []
    data = path.read_bytes().splitlines(keepends=True)
    records = []
    for i,line in enumerate(data):
        try:
            records.append(json.loads(line))
        except (ValueError,UnicodeDecodeError):
            if i != len(data)-1 or line.endswith(b"\n"):
                raise ValueError(f"Corrupt non-final record {i+1}: {path}")
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--field",type=int,default=3)
    ap.add_argument("--involution",choices=["auto","identity","frobenius"],default="auto")
    ap.add_argument("--min-n",type=int,default=2)
    ap.add_argument("--max-n",type=int,default=4)
    ap.add_argument("--graph",help="One named graph, e.g. K4, C5, P3")
    ap.add_argument("--metrics",choices=["unit","symmetric","directed"],default="unit",
                    help="directed includes symmetric metrics; output distinguishes them")
    ap.add_argument("--metric-reality",choices=["real","any"],default="real")
    ap.add_argument("--normalise-scale",action="store_true",help="Fix the first metric coefficient to 1; counts then use representatives modulo common scale")
    ap.add_argument("--timeout",type=float,default=60,help="Seconds per metric, 0 unlimited")
    ap.add_argument("--max-braidings",type=int,default=0,help="Per metric; 0 unlimited")
    ap.add_argument("--max-metrics",type=int,default=0,help="Per graph; 0 unlimited")
    ap.add_argument("--curvature",action="store_true")
    ap.add_argument("--star-only",action="store_true",help="Search only star-compatible braidings; count their full and star alpha spaces separately")
    ap.add_argument("--max-alpha",type=int,default=100000,help="Skip curvature for larger alpha families; their QLC counts remain exact")
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    if args.min_n < 2 or args.max_n < args.min_n or min(args.timeout,args.max_braidings,args.max_metrics,args.max_alpha) < 0:
        ap.error("Invalid range or negative limit")
    field = Field(args.field,args.involution)
    if args.normalise_scale and field.frobenius and args.metric_reality == "any":
        ap.error("For unrestricted extension-field metrics, scaling can change metric reality. Omit --normalise-scale or use --metric-reality real.")
    settings = {k:v for k,v in vars(args).items() if k not in ("output","timeout","max_braidings","max_metrics","max_alpha")}
    if not args.star_only:settings.pop('star_only')  # Preserve old unrestricted-run metadata.
    args.output.parent.mkdir(parents=True,exist_ok=True)
    # Prevent two local processes from reading/writing the same result file.
    import fcntl
    lock = args.output.with_suffix(args.output.suffix+".lock").open("a")
    try:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        ap.error("Another process is already writing this output file")
    previous = read_results(args.output)
    metadata = {"type":"meta","version":VERSION,"settings":settings,"field":field.description(),
                "calculus":"Omega_min, all endpoint path sums including returns",
                "counts":"labelled metrics and connections on one representative of each graph isomorphism class; no automorphism quotient",
                "metric_symmetry":"edge symmetry only; wedge(g)=0 is not separately imposed"}
    if args.star_only:
        metadata['braiding_scope']='star-compatible only'
        metadata['complete_graph_reduction']='unit metrics on K_n, n>=5: fixed-field descent'
        metadata['counts']+='; QLCs includes all alpha values only for the retained star-compatible braidings'
    if previous and previous[0] != metadata:
        ap.error("Output has a different run configuration; choose a new filename")
    completed = {r["key"]:r for r in previous if r.get("type") == "metric_complete" and r["complete"]}
    # Rewriting once removes an interrupted tail and obsolete partial metrics.
    # All family data is in the atomic per-metric record below.
    temp = args.output.with_suffix(args.output.suffix+".tmp")
    with temp.open("w") as out:
        for record in [metadata]+list(completed.values()):
            out.write(json.dumps(record,separators=(",",":"))+"\n")
        out.flush()
        os.fsync(out.fileno())
    os.replace(temp,args.output)
    orders = [int(args.graph[1:])] if args.graph else range(args.min_n,args.max_n+1)
    coverage = []
    with args.output.open("a",buffering=1) as out:
        for n in orders:
            for edges in graphs(n,args.graph):
                calc = Calculus(n,edges,field)
                nonzero_weights = sum(args.metric_reality == "any" or field.bar[a] == a for a in range(1,field.q))
                metric_coords = len(calc.arrows) if args.metrics == "directed" else len(calc.edges)
                expected_metrics = 1 if args.metrics == "unit" else nonzero_weights**(metric_coords-int(args.normalise_scale))
                metrics_seen = 0
                for metric in metrics(calc,args.metrics,args.metric_reality,args.normalise_scale):
                    if args.max_metrics and metrics_seen >= args.max_metrics:
                        break
                    metrics_seen += 1
                    weights = [metric[e] for e in calc.arrows]
                    key = json.dumps([n,edges,weights],separators=(",",":"))
                    if key in completed:
                        continue
                    start = time.monotonic()
                    families = []
                    status = "interrupted"
                    try:
                        for values,status in sigma_solutions(calc,metric,args.timeout,args.max_braidings,args.star_only):
                            if values is not None:
                                families.append(analyse_sigma(calc,metric,values,args.curvature,args.max_alpha))
                    except KeyboardInterrupt:
                        status = "interrupted"
                    totals = {k:sum(r[k] for r in families) for k in ("QLCs","star_QLCs")}
                    for k in ("flat_QLCs","flat_star_QLCs"):
                        totals[k] = sum(r[k] for r in families) if all(r[k] is not None for r in families) and args.curvature else None
                    real = all(field.bar[w] == w for w in weights)
                    record = {"type":"metric_complete","key":key,"n":n,"edges":edges,
                              "arrows":calc.arrows,"two_paths":calc.paths,"alpha_edges":calc.alpha_edges,
                              "metric":weights,"edge_symmetric":all(metric[(x,y)]==metric[(y,x)] for x,y in edges),
                              "metric_real":real,"complete":status=="complete","status":status,
                              "braidings":len(families),"invertible_braidings":sum(r["invertible_sigma"] for r in families),
                              "star_braidings":sum(r["sigma_star_preserving"] for r in families),
                              "star_QRGs":totals["star_QLCs"] if real else 0,
                              **totals,"families":families,"seconds":time.monotonic()-start}
                    out.write(json.dumps(record,separators=(",",":"))+"\n")
                    out.flush()
                    os.fsync(out.fileno())
                    print(json.dumps({k:record[k] for k in ("n","edges","edge_symmetric","complete","status","braidings","QLCs","star_QLCs","flat_QLCs","seconds")}),flush=True)
                    if status == "interrupted":
                        return 130
                coverage.append({"n":n,"edges":edges,"expected_metrics":expected_metrics,
                                 "visited_metrics":metrics_seen,"all_metrics_visited":metrics_seen==expected_metrics})
    # CSV contains one row per tested metric, with completion flags.
    records = [r for r in read_results(args.output) if r.get("type") == "metric_complete"]
    columns = ["n","edges","metric","edge_symmetric","metric_real","complete","status","braidings",
               "invertible_braidings","star_braidings","QLCs","star_QLCs","star_QRGs","flat_QLCs","flat_star_QLCs","seconds"]
    with args.output.with_suffix(".csv").open("w",newline="") as out:
        writer = csv.DictWriter(out,fieldnames=columns)
        writer.writeheader()
        for r in records:
            writer.writerow({k:r[k] for k in columns})
    run_summary = {"field":field.description(),"settings":settings,
                   "limits":{k:getattr(args,k) for k in ("timeout","max_braidings","max_metrics","max_alpha")},
                   "coverage":coverage,"complete":all(r["complete"] for r in records) and all(c["all_metrics_visited"] for c in coverage),
                   "curvature_complete":args.curvature and all(all(f["curvature_complete"] for f in r["families"]) for r in records)}
    run_summary["curvature_complete"] &= run_summary["complete"]
    args.output.with_suffix(".run.json").write_text(json.dumps(run_summary,indent=2)+"\n")
    print(f"Saved {args.output} and {args.output.with_suffix('.csv')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
