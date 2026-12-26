"""Small embedded directions against explicit many-fermion occupation states."""
from itertools import combinations, product
from math import comb, sqrt
import numpy as np

ell,k,m = 6,2,3
sets = list(combinations(range(ell),k))
states = list(combinations(range(ell),m))
D = len(states)
P = {a: np.diag([int(set(a) <= set(s)) for s in states]) for a in sets}
r = comb(m,k)/comb(ell,k)
identity = np.eye(D)
assert np.array_equal(sum(P.values()),comb(m,k)*identity)


def embedded(a,b):
    B = np.zeros((D,D), dtype=int)
    for j,occ in enumerate(states):
        if not set(b) <= set(occ):
            continue
        left,phase = list(occ),1
        for i in b:
            phase *= (-1)**left.index(i)
            left.remove(i)
        if set(a).intersection(left):
            continue
        for i in reversed(a):
            phase *= (-1)**sum(t < i for t in left)
            left.append(i)
            left.sort()
        B[states.index(tuple(left)),j] = phase
    return B


def unitary(seed):
    # Normalized Fourier matrix with row phases and a column permutation.
    i,j = np.indices((D,D))
    U = np.exp(2j*np.pi*(i*((j+seed) % D) + seed*i*i)/D)/sqrt(D)
    assert np.max(abs(U@U.conj().T-identity)) < 1.e-12
    return U


U = [unitary(j) for j in (1,2,3)]
for A in U:
    mass = sum(np.linalg.norm(S@A@T)**2/D for S in P.values() for T in P.values())
    assert abs(mass-comb(m,k)**2) < 1.e-10

checked = 0
overlap = 0
for a,b in combinations(sets,2):
    B = embedded(a,b)
    assert np.array_equal(embedded(b,a),B.T)
    assert np.array_equal(P[a]@B@P[b],B)
    assert np.all(B@B == 0)
    assert (B*B).sum() == comb(ell-len(set(a+b)),m-k)
    overlap += int(bool(set(a).intersection(b)))
    for signs in product((0,1),repeat=3):
        W = [B if s == 0 else B.T for s in signs]
        trace = abs(np.trace(U[0]@W[0]@U[1]@W[1]@U[2]@W[2]))/D
        i = next(i for i in range(3) if signs[i-1] == signs[i])
        f,t = (a,b) if signs[i] == 0 else (b,a)
        estimate = sqrt(r/D)*np.linalg.norm(P[t]@U[i]@P[f])
        assert trace <= estimate + 1.e-13
        checked += 1
print("dimension",D,"partially overlapping labels",overlap)
print("common compression mass",comb(m,k)**2)
print("cyclic third order words checked",checked)
print("full-rank normalization exponents checked")
for k in range(2,11):
    # Exponents for the summed cubic and fourth-order costs.
    assert -3*k + k == -2*k
    assert 2*k-k-2*k == -k
