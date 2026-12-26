"""Blockade-chain moments and finite checks. Uses stdlib, NumPy and SciPy."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from collections import defaultdict


@lru_cache(None)
def allowed(order):
    # Rank of the continuous particle labels must increase across every occupied bond.
    for j in order:
        k = (j+1) % 4
        if k in order and order.index(j) > order.index(k):
            return False
    return True


@lru_cache(None)
def insertions(order):
    for_list = []
    for j in range(4):
        if j not in order:
            for i in range(len(order)+1):
                larger = order[:i] + (j,) + order[i:]
                if allowed(larger):
                    for_list.append((larger, i))
    return tuple(for_list)


def apply(state):
    nxt = defaultdict(F)
    for (order, p), coeff in state.items():
        for larger, i in insertions(order):  # create a fresh label
            nxt[larger, p[:i]+(0,)+p[i:]] += coeff
        for i, power in enumerate(p):  # remove and integrate between adjacent ranks
            smaller = order[:i]+order[i+1:]
            exponents = list(p[:i]+p[i+1:])
            q = coeff/(power+1)
            for bound, sign in ((i, 1), (i-1, -1)):
                if bound < 0:  # endpoint 0
                    continue
                b = exponents.copy()
                if bound < len(b):  # otherwise endpoint 1
                    b[bound] += power+1
                nxt[smaller, tuple(b)] += sign*q
    return {k: c for k, c in nxt.items() if c}


def moments(m):
    state = {((1, 3), (0, 0)): F(1), ((3, 1), (0, 0)): F(1)}
    result = []
    for k in range(m+1):
        moment = F(0)
        for (order, powers), coeff in state.items():
            if order in ((1, 3), (3, 1)):
                i, j = powers
                moment += coeff/((i+1)*(i+j+2))
        result.append(moment)
        if k < m:
            state = apply(apply(state))
    return result


def certify():
    m = 19
    t = F(6942, 3125)
    vals = moments(m)
    assert vals[:2] == [1, F(7, 3)]
    v = sum((-t*t)**k*w/factorial(2*k) for k, w in enumerate(vals))
    err = (4*t)**(2*m+2)/factorial(2*m+2)
    assert F(3714, 100000) < v-err and v+err < F(37141, 1000000)
    print('A2 moments 0..8', *(str(q) for q in vals[:5]))
    print('A2 at 2.22144 %.12f error <= %.4g' % (float(v), float(err)))
    return float(v)


def physical(a, extra, M=2):
    """Independent site-space adjacency matrix via allowed circular spacings."""
    import numpy as np
    from scipy.sparse import csr_matrix
    A, B = a+extra//2, a+(extra+1)//2
    K = A+B
    N = M*K
    basis = [()]

    def extend(state):
        start = state[-1]+a+1 if state else 0
        stop = min(N, state[0]+N-a) if state else N
        for j in range(start, stop):
            child = state+(j,)
            basis.append(child)
            extend(child)

    extend(())
    indices = {x: i for i, x in enumerate(basis)}
    coeff = np.ones(B)
    if extra == 1:
        coeff[0] = .65
    coeff /= np.linalg.norm(coeff)
    psi = np.zeros(len(basis))
    rows, cols = [], []
    for i, state in enumerate(basis):
        for k in range(len(state)):
            rows.append(i)
            cols.append(indices[state[:k]+state[k+1:]])
        if len(state) == M and all(j//K == k and j % K >= A
                                   for k, j in enumerate(state)):
            psi[i] = np.prod([coeff[j % K-A] for j in state])
    H = csr_matrix((np.ones(len(rows))/np.sqrt(a), (rows, cols)),
                   shape=(len(basis),)*2)
    H = H+H.T
    assert abs(psi@psi-1) < 1e-12
    coord = np.arange(B)
    var = (np.sum(coeff)**2 + sum(
        np.sum(coeff[coord < B+z-a]**2)*np.sum(coeff[coord > z+a-A]**2)
        for z in range(A)))/a
    assert abs(np.linalg.norm(H@psi)**2/M-var) < 1e-11
    return H, psi, var


def test_physical(limit):
    import numpy as np
    from scipy.sparse.linalg import expm_multiply
    print('a extra M dim var/cell A(2.22144) grid_best_tau grid_best_F')
    for extra in range(3):
        for M, a in [(2, 4), (2, 8), (2, 16), (3, 4)]:
            H, p, var = physical(a, extra, M)
            v = p@expm_multiply(-2.22144j*H, p)
            assert abs(v.imag) < 1e-10
            if a == 16:
                assert abs(v.real-limit) < .03 and abs(var-7/6) < .2
            tau = np.linspace(3.5, 5.5, 41)
            A = expm_multiply(-1j*H, p, start=tau[0], stop=tau[-1],
                              num=len(tau)) @ p
            idx = np.argmax(abs(A))
            print(a, extra, M, len(p), '%.6f %.7f %.2f %.6f' %
                  (var, v.real, tau[idx], abs(A[idx])**2))


if __name__ == '__main__':
    test_physical(certify())
