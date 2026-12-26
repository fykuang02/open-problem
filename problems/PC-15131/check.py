"""Separate finite tests of the variational identity and the tunneling coefficient."""
from fractions import Fraction as F
from itertools import combinations
import functools
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def maps(n):
    d = np.abs(np.arange(n)[:, None]-np.arange(n)[None, :])
    w = 1/(np.minimum(d, n-d)+np.eye(n))-np.eye(n)
    assert np.min(np.linalg.eigvalsh(w+2*np.eye(n))) > -1e-12
    return w


def leading(n):
    # Dynamic program on overturned Z-spins, with no matching integral as input.
    full = 2**n-1
    def dist(i, j):
        return min(j-i, n-(j-i))
    @functools.lru_cache(None)
    def rec(S):
        if not S:
            return F(1)
        wall = sum(((S>>j) ^ (S>>((j+1)%n))) & 1 for j in range(n))
        cost = 2*wall if S != full else 1
        return sum(rec(S ^ (1<<i) ^ (1<<j)) / (cost*dist(i, j))
                   for i, j in combinations([v for v in range(n) if S>>v & 1], 2))
    @functools.lru_cache(None)
    def haf(S):
        if not S:
            return F(1)
        i, *rest = [j for j in range(n) if S>>j & 1]
        return sum(haf(S ^ (1<<i) ^ (1<<j))/dist(i, j) for j in rest)
    m = n//2
    c, a = rec(full), haf(full)
    assert a*F(1, 6)**(m-1) <= c <= a
    b = sum(F(1, dist(0,j)) for j in range(1, n, 2))
    assert a >= b**m*F(math.factorial(m), m**m)
    return c


def solve(n, g, parity):
    w = maps(n)
    labels = np.array([x for x in range(2**n) if x.bit_count()%2==parity])
    def flip(i, strings=labels):
        return strings ^ (1 << (i%n))
    def neighbor(i):
        return np.searchsorted(labels, flip(i+1, flip(i)))
    x = 1-2*((labels[:, None] >> np.arange(n)) & 1)
    v = np.sum(x*(x@w), axis=1)/2
    I = np.arange(len(labels))
    mat = coo_matrix((np.r_[g*v, -np.ones(n*len(I))],
                      (np.tile(I, n+1),np.hstack([I]+[neighbor(i) for i in range(n)])))).tocsr()
    e, vec = eigsh(mat, k=1, which='SA', v0=np.ones(len(I)), tol=1e-13)
    return e[0],vec[:,0],labels,x,w,v,mat


def test(n, g):
    both = [solve(n, g, p) for p in [0,1]]
    e, psi, labels, x, w, v, mat = min(both, key=lambda x:x[0])
    u, _, other, _, _, _, op = max(both, key=lambda x:x[0])
    def to_other(i):
        return np.searchsorted(other, labels ^ (1<<i))
    r = n//2
    z = np.zeros_like(psi)
    Y = []
    for i in range(r):
        z[to_other(i)] += psi
        y = np.zeros_like(psi)
        y[to_other(i)] = psi*x[:,i]
        Y.append(y)
    q = z @ (op@z-e*z)
    E = psi**2 @ v
    rhs = -4*g*r*E/n + 2*g*np.sum(w[:r,:r]*(np.array(Y) @ np.array(Y).T))
    assert abs(q-rhs)<1e-10 and (u-e)*(z@z)<=q+1e-10
    d = (e+n-g*E)/n
    assert d<=64*g*g and -E/n<=8*math.sqrt(d)
    C = x.T @ (psi[:,None]**2*x)
    b = np.fft.fft(w[0]).real + 2
    c = np.fft.fft(C[0]).real
    assert -2*E<=b@np.maximum(1-c,0)+1e-10
    return u-e, d, q/(z@z)


for n in range(4,15,2):
    t = leading(n)
    gap, d, bound = test(n, .08)
    print('L=%d a=%s  g=.08 splitting=%.6e  d=%.7f  block quotient=%.7f'%
          (n,str(t),gap,d,bound))
    if n<=8:
        plus,minus=(solve(n,.005,p)[0] for p in (0,1))
        ratio=(plus-minus)/(2*(-1)**(n//2-1)*float(t)*.005**(n//2))
        assert abs(ratio-1)<.02
        print('  g=.005 signed splitting / leading term = %.6f'%ratio)
