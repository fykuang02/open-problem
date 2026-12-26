"""Exact single-site insertion test. Run with Python 3.10+ and no dependencies."""
from collections import defaultdict
from functools import lru_cache
from math import gcd

K = 10**9
A = 78549266             # K times the rational upper bound on c_*(12)
X = (10, 11)             # new site comes last, after the five environment orbitals
BATH = (1 << 4) | (1 << 9)


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


@lru_cache(None)
def links(s, bath):
    """Column of J (bath=True) or V. There are four neighbors and two spins."""
    entries = []
    for spin in range(2):
        p = 4 + 5*spin if bath else X[spin]
        for j in range(5*spin, 5*spin + 4):
            if ((s >> p) ^ (s >> j)) & 1:
                between = ((1 << p) - (2 << j)) & s
                entries.append((s ^ (1 << p) ^ (1 << j), (-1)**between.bit_count()))
    return entries


def onsite(s, p, q):
    return (1 - ((s >> p) & 1) - ((s >> q) & 1))**2


def apply(op, v, u):
    """Sparse action. H and G are in units 1/K, Y in units 1/5000.

    Use a formal coefficient 1 in place of sqrt(20). There is only one
    Hamiltonian in each term, and the power is recovered from the change
    of bath occupancy after projection.
    """
    z = defaultdict(int)
    for s, w in v.items():
        if op == 'Y':
            z[s] += 4876*w
            for j, t in links(s, False):
                z[j] += 395*w*t
                for k, v2 in links(j, False):
                    z[k] += 31*w*t*v2
        elif op in ('H', 'G'):
            z[s] += (u//2)*sum(onsite(s, j, j+5) for j in range(4))*w
            for j, t in links(s, True):
                z[j] -= (K//4)*w*t
            if op == 'G':
                z[s] += ((u//2)*onsite(s, *X) + 4*A + (12*K-u)//2)*w
                for j, t in links(s, False):
                    z[j] -= K*w*t
        else:
            raise ValueError(op)
    return z


def column(s, u):
    """Minus four times the spin-averaged relative energy, up to scale."""
    out = defaultdict(int)
    for p in X:
        for word, c in [('YGY', -2), ('HYY', 1), ('YYH', 1)]:
            vec = {s | (1 << p): c}
            for op in reversed(word):
                vec = apply(op, vec, u)
            for state, w in vec.items():
                if state >> 10 == 1 << (p-10):
                    r = state & 1023
                    i, j = (s & BATH).bit_count(), (r & BATH).bit_count()
                    require(abs(i-j) <= 1, 'bath transition')
                    # Congruence by (sqrt(20))**n_bath on both sides.
                    out[r] += w*20**max(i, j)
    return out


def positive(m):
    """Sylvester criterion by symmetric fraction-free elimination."""
    n = len(m)
    require(all(m[j][i] == m[i][j] for i in range(n) for j in range(i)), 'symmetry')
    # Divide by a positive common factor first.
    scale = gcd(*(v for row in m for v in row))
    require(scale > 0, 'zero block')
    m = [[v//scale for v in row] for row in m]
    prev = 1
    for k in range(n):
        pivot = m[k][k]
        require(pivot > 0, ('nonpositive leading principal minor', n, k))
        for i in range(k+1, n):
            for j in range(i, n):
                m[i][j], rem = divmod(pivot*m[i][j]-m[k][i]*m[k][j], prev)
                require(rem == 0, 'Bareiss division')
        prev = pivot
    return n


def check(u):
    require(K % 4 == u % 2 == 0, 'exact scales')
    require(11996*K//1000 <= u <= 12*K, 'u')
    groups = defaultdict(list)
    for s in range(1024):
        groups[((s & 31).bit_count(), (s >> 5).bit_count())].append(s)
    n = 0
    for states in groups.values():
        cols = [column(s, u) for s in states]
        allowed = set(states)
        require(all(set(c).issubset(allowed) for c in cols), 'spin counts')
        n += positive([[c.get(t, 0) for c in cols] for t in states])
    require(n == 1024 and len(groups) == 36, 'coverage')
    print('PASS site U/t =', u, '/', K, 'blocks', len(groups),
          'max size', max(map(len, groups.values())), 'positive leading minors', n)


if __name__ == '__main__':
    require(48*A*A + 149*A*K > 12*K*K and A > 0, 'upper bound on c_*(12)')
    for endpoint in (11996*K//1000, 12*K):
        check(endpoint)
