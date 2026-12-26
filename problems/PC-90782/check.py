"""Check Gaussian averages and source derivatives through fourth order."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

from fractions import Fraction as F
from itertools import combinations, product
from math import e, exp, factorial
import numpy as np


def verify(n):
    # 4 A_ij = 2 transposition - identity, in the spin basis
    dim = 1 << n
    ident = np.eye(dim, dtype=np.int64)
    basis = np.arange(dim)
    bonds = []
    obs = 1 - 2 * ((basis ^ (basis >> 1)) & 1)
    for i, j in combinations(range(n), 2):
        x = ((basis >> i) ^ (basis >> j)) & 1
        bonds.append(2 * ident[basis ^ (x << i) ^ (x << j)] - ident)

    def wick(word):
        counts = tuple(word.count(i) for i in range(len(bonds)))
        if any(c % 2 for c in counts):
            return 0
        return 3 if 4 in counts else 1

    def diag(word):
        value = ident
        for k in word:
            value = value @ bonds[k]
        return np.diag(value)

    def coeff(m):
        z, zz, source = 0, 0, 0
        for word in product(range(len(bonds)), repeat=2*m):
            w = wick(word)
            if not w:
                continue
            z += w * int(diag(word).sum())
            for j in range(2*m+1):
                left, right = diag(word[:j]), diag(word[j:])
                a = factorial(2*m) // (factorial(j)*factorial(2*m-j))
                zz += w*a*int(left.sum()*right.sum())
                source += w*a*int((left @ obs)*(right @ obs))
        den = (16*n)**m * factorial(2*m) * dim
        return F(z, den), F(zz, den*dim), F(source, den*dim)

    a, aa, c = coeff(1)
    b, bb, h = coeff(2)
    return a/n, (b-a*a/2)/n, (n-1)*c, (n-1)*(h-aa*c)


def lagrange(rows, x):
    result = [F(0)] * 4
    for i, row in enumerate(rows, start=1):
        scale = F(1)
        for j in range(1, len(rows)+1):
            if j != i:
                scale *= (x-F(1,j))/(F(1,i)-F(1,j))
        for j, entry in enumerate(row):
            result[j] += scale * entry
    return tuple(result)


d = 0.001
r = 2 * exp(2+d/2)
root_bound = d*r*r / (1-d*r)
assert root_bound < 1-1/e
print(f'root majorant {root_bound:.9f}')
rows = [verify(n) for n in range(1, 6)]
print('N    pressure b2,b4    tilted variance b2,b4')
for n, row in enumerate(rows, start=1):
    print(n, *row)
    assert row == lagrange(rows[:3], F(1,n))
limit = lagrange(rows[:3], F(0))
print('inf', *limit)
assert limit[:3] == (F(3,64), -F(1,512), F(1,16))
