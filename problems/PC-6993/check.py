"""Run with python -I -B -X utf8 check.py and NumPy."""
from itertools import combinations
from fractions import Fraction as F
from math import comb, isqrt
from collections import defaultdict
import numpy as np


def data(L):
    j = np.arange(L)
    a = np.minimum(j, L-j)
    s = np.sign(a[None, :]-a[:, None])
    c = np.cos(2*np.pi*j/L)
    f = (c[:, None]-c[None, :])/2
    return s, f


def calc(L, n, q, sign):
    V = L*L
    s, f = data(L)
    M = int(abs(s).sum())
    u, r = n/M, n*(M-n)/(M*(M-1))
    g = s*np.roll(s, q, (0, 1))
    diag = n - abs(g).sum()*n*(n-1)/(M*(M-1))
    bragg = 2*(diag + sign*r*g.sum())/(V*V)
    pair = ((u-r)*(f*f).sum() + r*abs(f).sum()**2)/(V*V)
    return bragg, pair, (n*n-M*r)/(V*V)


def test_pair():
    # Momentum indices for down spins label physical -k.
    L, n = 4, 7
    V = L*L
    s, f = (a.ravel() for a in data(L))
    masks = {}
    for I in combinations(np.flatnonzero(s).tolist(), n):
        masks[sum(1 << k for k in I)] = int(np.prod(s[list(I)]))
    z = len(masks)
    pair = defaultdict(float)
    for m, v in masks.items():
        for k in range(V):
            if (m >> k) & 1:
                pair[m ^ (1 << k)] += v*f[k]/V
    p = sum(x*x for x in pair.values())/z
    cross = n*n
    for j in range(1, V):
        q = divmod(j, L)
        up, down = defaultdict(int), defaultdict(int)
        for m, v in masks.items():
            for k in range(V):
                if not (m >> k) & 1:
                    continue
                for d in (1, -1):
                    h = (k//L + d*q[0])%L * L + (k%L + d*q[1])%L
                    if (m >> h) & 1:
                        continue
                    i, b = sorted((k, h))
                    parity = (m >> (i+1) & ((1 << (b-i-1))-1)).bit_count()
                    mp = m ^ (1 << k) ^ (1 << h)
                    if d == 1:
                        up[mp, m] += v*(-1)**parity
                    else:
                        down[m, mp] += v*(-1)**parity
        cross += sum(v*down.get(k, 0) for k, v in up.items())/z
        for sign in (-1, 1):
            obs = sum((up.get(k, 0)+sign*down.get(k, 0))**2
                      for k in up.keys() | down.keys())/(z*V*V)
            br, pair0, dbl = calc(L, n, q, sign)
            assert abs(br-obs) < 1e-13 and abs(pair0-p) < 1e-13
    assert abs(cross/(V*V)-dbl) < 1e-13
    print('explicit paired expansion checked', z, 'configurations')


def bench(L):
    V, n = L*L, 7*L*L//16
    M = V-2*L+2
    s, _ = data(L)
    assert abs(s).sum() == M and s.sum() == 0
    E = F(1, isqrt(comb(M, n)))
    if L >= 16:
        assert 1000*E < F(421, 10**33)
        assert 2*F(88, 5)*1000*E/(1-1000*E) < F(15, 10**30)
    r = F(n*(M-n), M*(M-1))
    x, y = np.indices((L, L))
    stripe = (x%8 != 0)*(-1)**(x+y)*np.where(x%8 < 4, 1, -1)
    assert (stripe == 1).sum() == (stripe == -1).sum() == n
    c, d = (L//8, 0), (5*L//8, L//2)
    bonds = sum(((stripe == 1) & (np.roll(stripe, a, axis=b) == -1)).sum()
                for a in (1, -1) for b in (0, 1))
    print(L, 'S charge spin pair', abs(np.fft.fft2(abs(stripe))[c]/V)**2,
          abs(np.fft.fft2(stripe)[d]/V)**2, bonds/(16*V*V))
    print(L, 'P charge spin pair', calc(L, n, c, 1)[0], *calc(L, n, d, -1)[:2])
    for t in (F(0), F(-1, 5)):
        delta = 8*(n*n-M*r)/(V*V) + 8*F(n, M)*t*(L-2)/V
        C = 16+8*abs(t)
        gain = (C*E)**2/(delta*(1-E))
        assert delta > 1 and gain < F(1, 10**11)
        print(L, float(t), 'gap, eps, gain', float(delta), float(E), float(gain))


if __name__ == '__main__':
    test_pair()
    for size in (8, 16, 24, 32):
        bench(size)
