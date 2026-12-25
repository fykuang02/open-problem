"""Exact six-orbital moments of real vectors in the basis of check_star.

A pair ((number_up, number_down), v) encodes the state S v / ||S v||.
All sparse matrices act after similarity by S. Fractions are introduced
only after each unnormalized integer numerator has been computed.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_star import old, one_spin, assemble
from full_data import WORDS, SKEW
from alt.z_operators import residual


@lru_cache(maxsize=1)
def base_terms():
    # -8 S^{-1} O S for the nine v1 observables, D_*, R_*, O_1, O_2.
    d, r = [], []
    def both(terms, c, x, y):
        terms.extend([(c, x, y), (c, y, x)])
    both(d, -8, old.shell(0), old.parity(0))
    for j, k in product(old.NEIGHBORS, repeat=2):
        if j == k:
            continue
        both(d, 8, old.bond(j, k), old.parity(j))
        both(r, -4, old.product(old.parity(j), old.parity(k)), old.I)
        J = old.combine((1, old.hop(j, k)), (-1, old.hop(k, j)))
        r.append((-16, J, J))
    terms = [old.residual_terms([int(i == j) for j in range(9)], 0)
             for i in range(9)]
    terms.extend((d, r, residual(1, 0), residual(0, 1)))
    return {i: [t for t in block if t[0]] for i, block in enumerate(terms)}


@lru_cache(maxsize=4)
def letters(j):
    return one_spin(6, 0, j)


def sparse(items, up, down):
    return {k: [(i, j, x) for (i, j), x in M.items()]
            for k, M in assemble(items, up, down).items()}


def mv(A, v):
    w = [0] * len(v)
    for i, j, a in A:
        w[i] += a * v[j]
    return w


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def oriented(A, v, weight, dual, accum):
    # Each letter is twice its observable, G and G2 are tripled.
    # The real quadratic form of [G,W] is <Gv,(W-W^dagger)v>_S.
    @lru_cache(maxsize=None)
    def act(w):
        return v if not w else mv(A[w[0]], act(w[1:]))
    for i, w in enumerate(WORDS):
        # A reversed word acts as its adjoint in the S^2 metric.
        accum[i] += dot(dual, act(w))
    for g, flag in (('G', False), ('G2', True)):
        gv = [x*y for x, y in zip(weight, mv(A[g], v))]
        for i, w in enumerate(SKEW, len(WORDS)):
            if ('V' in w) == flag:
                accum[i] += dot(gv, act(w)) - dot(gv, act(w[::-1]))
    act.cache_clear()


def eval6(vectors):
    """Return rows [Z9, D_*, R_*, O1/64, O2/64, *WORDS, *positive commutators]."""
    grouped = {}
    for idx, (sec, v) in enumerate(vectors):
        nu, nd = sec
        if not (0 <= nu <= 6 and 0 <= nd <= 6):
            raise ValueError('Invalid six-orbital spin sector')
        grouped.setdefault((nu, nd), []).append((idx, v))
    out = [None] * sum(map(len, grouped.values()))
    states = [[m for m in range(64) if m.bit_count() == k] for k in range(7)]
    scales = [4 * (1 << len(w)) for w in WORDS]
    scales.extend(12 * (1 << len(w)) for w in SKEW)
    for (nu, nd), group in grouped.items():
        up, down = states[nu], states[nd]
        weight = [20 ** ((i >> 5) + (j >> 5)) for i, j in product(up, down)]
        base = sparse(base_terms(), up, down)
        ops = [sparse(letters(j), up, down) for j in range(1, 5)]
        for idx, v in group:
            if len(v) != len(weight) or any(type(x) is not int for x in v):
                raise ValueError('Expected an integer vector of the sector dimension')
            dual = [x*y for x, y in zip(weight, v)]
            norm = dot(dual, v)
            if norm <= 0:
                raise ValueError('Zero vector')
            row = [Fraction(-dot(dual, mv(base[i], v)), 8*norm*(64 if i >= 11 else 1))
                   for i in range(13)]
            accum = [0] * len(scales)
            for A in ops:
                oriented(A, v, weight, dual, accum)
            row.extend(Fraction(z, d*norm) for z, d in zip(accum, scales))
            out[idx] = row
    return out

