#!/usr/bin/env python3
"""All unit-metric K_n QLC families from the classification, for n >= 5.

The automatic-star theorem forces every braiding into the prime field.
Odd-characteristic braidings are the sign partitions when p divides n,
or the uniform and distinguished-vertex families otherwise. In
characteristic two the unique braiding has r = 1 + n (mod 2).
Full alpha spaces, including non-star connections over extension fields,
are computed and checked by the original tensor and linear-algebra code.
"""
import itertools as it
from math import comb
import time

from qlc_finite_fields import Field, Calculus, analyse_sigma


def classify_complete(n, q):
    if n < 5:
        raise ValueError('The complete-graph classification requires n >= 5')
    start = time.monotonic()
    f = Field(q)
    p = f.p
    calc = Calculus(n, list(it.combinations(range(n), 2)), f)
    metric = {e: 1 for e in calc.arrows}
    families = []
    seen = set()

    def add(r):
        values = tuple((r(y, z) - int(x == z)) % p for x, y, z in calc.paths)
        if values in seen:
            raise AssertionError('Repeated braiding in the complete-graph classification')
        seen.add(values)
        family = analyse_sigma(calc, metric, list(values))
        assert family['invertible_sigma'] and family['sigma_star_preserving']
        families.append(family)

    if p == 2:
        add(lambda y, z: (n + 1) % 2)
        expected = (1, q, p)
    elif n % p == 0:
        # Fix s_0=1 to identify s and -s. The number of minus signs is 0 mod p.
        for size in range(0, n, p):
            for minus in it.combinations(range(1, n), size):
                signs = [-1 if x in minus else 1 for x in range(n)]
                add(lambda y, z: -signs[y] * signs[z])
        count = sum(comb(n, size) for size in range(0, n + 1, p)) // 2
        expected = (count, count, count)
    else:
        for residue, r in ((-1, 0), (3, 2), (4, 1)):
            if (n - residue) % p == 0:
                add(lambda y, z: r)
        exceptional = (n*n - 4*n + 2) % p == 0
        if exceptional:
            for vertex in range(n):
                add(lambda y, z: 1 if vertex in (y, z) else n - 1)
        alpha_family = int((n + 1) % p == 0)
        inner = int((n - 3) % p == 0) + int((n - 4) % p == 0) + n*exceptional
        expected = (alpha_family + inner, q*alpha_family + inner, p*alpha_family + inner)

    totals = (len(families), sum(f['QLCs'] for f in families),
              sum(f['star_QLCs'] for f in families))
    assert totals == expected, (n, q, totals, expected)
    return dict(n=n, field=q, complete=True,
                method='complete-graph classification and automatic-star theorem; full alpha spaces',
                classification_version=1, families=families,
                braidings=totals[0], QLCs=totals[1], star_QLCs=totals[2],
                star_braidings=totals[0], seconds=time.monotonic()-start)
