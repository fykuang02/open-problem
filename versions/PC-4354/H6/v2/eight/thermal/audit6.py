"""Exact cross-check of the six-orbital moment routines."""
from moments6 import eval6, old, letters, assemble, product, dot, Fraction
from random import Random
from math import comb
import sys
import check_star as cs
import full_data as fd


def test_exact(vectors, rows):
    residual = old.blocks(cs.star_terms())
    by_sector = {tuple(sec): (v, row) for (sec, v), row in zip(vectors, rows)}
    for sec, matrix in residual:
        if sec not in by_sector:
            continue
        v, row = by_sector[sec]
        up, down = [[x for x in range(64) if x.bit_count() == n] for n in sec]
        wt = [20**((i >> 5) + (j >> 5)) for i, j in product(up, down)]
        norm = sum(w*x*x for w, x in zip(wt, v))
        left = 48 * sum(x * dot(r, v) for x, r in zip(v, matrix))
        for j in range(1, 5):
            W = cs.word_sum(assemble(letters(j), up, down))
            left += 2 * sum(wt[i]*v[i]*a*v[k] for (i, k), a in W.items())
        coeffs = [*fd.Z, fd.REBASE, fd.R2, 64*fd.ALPHA, 64*fd.BETA]
        right = fd.BOUND6 - dot(row[:13], coeffs) + dot(row[13:], fd.C + fd.SC)
        if Fraction(left, 384*norm) != right:
            raise ArithmeticError(('mismatch with check_star', sec))
    print('Exact recombination with check_star passed.')


if __name__ == '__main__':
    rng = Random(101)
    vectors = [((u, d), [rng.randrange(-10000, 10000)
                         for _ in range(comb(6, u)*comb(6, d))])
               for u, d in [(3, 3), (2, 1), (5, 1), (0, 0)]]
    rows = eval6(vectors)
    test_exact(vectors, rows)
