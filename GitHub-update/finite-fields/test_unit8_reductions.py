#!/usr/bin/env python3
"""Check the multipartite reductions against tensor equations and the archive."""
from read_catalogue import records

from complete_unit8_cases import CASES, solve_case
from qlc_finite_fields import Calculus, Field, graphs


def check_equations(name, q):
    f = Field(q)
    calc = Calculus(8, list(graphs(8))[CASES[name]], f)
    p = calc.p
    variables = {edge: {(i,): 1} for i, edge in enumerate(calc.arrows)}
    minus_one = {(): f.neg[1]}
    replacements = [p.add(variables[b,c], minus_one if a == c else {})
                    for a,b,c in calc.paths]

    def substitute(poly):
        result = {}
        for monomial, coefficient in poly.items():
            term = {(): coefficient}
            for i in monomial:
                term = p.mul(term, replacements[i])
            result = p.add(result, term)
        return result

    def canonical(polys):
        result = set()
        for poly in polys:
            if poly:
                coefficient = poly[min(poly)]
                result.add(tuple(sorted(p.scale(poly, f.inv[coefficient]).items())))
        return result

    reduced = []
    for a in range(8):
        hminusone = {(): (-(len(calc.neighbors[a])+1)) % f.p}
        for j in calc.neighbors[a]:
            hminusone = p.add(hminusone, variables[j,a])
        for d in calc.neighbors[a]:
            reduced.append(p.add(p.add(variables[d,a], minus_one),
                                 p.scale(p.mul(hminusone, p.add(variables[a,d], minus_one)), f.neg[1])))
        for c in range(8):
            if c == a:
                continue
            common = set(calc.neighbors[a]) & set(calc.neighbors[c])
            s = dict(minus_one)
            for j in common:
                s = p.add(s, variables[j,c])
            for d in common:
                reduced.append(p.add(variables[d,c], p.scale(p.mul(variables[a,d],s), f.neg[1])))
    original = calc.sigma_equations({edge:1 for edge in calc.arrows})
    assert canonical(map(substitute, original)) == canonical(reduced), (name, q)


def check_zero_propagation():
    calc = Calculus(8, list(graphs(8))[CASES['k2222']], Field(5))
    for start in calc.arrows:
        seen = {start}
        pending = [start]
        while pending:
            a,b = pending.pop()
            for c in calc.neighbors[b]:
                if c != a and (b,c) not in seen:
                    seen.add((b,c))
                    pending.append((b,c))
        assert seen == set(calc.arrows), start


def check_archive():
    for q in (3,4,5,7,9,11,13,25):
        for name,i in CASES.items():
            reference = list(records('unit',8,q,i))
            computed = solve_case(name,q)['record']
            def signature(fams):
                return {tuple(f['lambda']):(f['alpha_basis'],f['star_alpha_basis'],
                    f['QLCs'],f['star_QLCs'],f['invertible_sigma'],f['sigma_star_preserving'])
                        for f in fams}
            assert len(reference)<=1
            expected=signature(reference[0]['families']) if reference else {}
            assert signature(computed['families'])==expected,(q,name)
            print(f'F{q} {name}: {len(expected)} braidings checked')


if __name__=='__main__':
    for q in (2,3,5):
        for name in CASES:
            check_equations(name,q)
    check_archive()
