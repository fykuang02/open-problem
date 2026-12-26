"""Finite tests for the conditional replica and annulus calculations."""
from itertools import product, combinations_with_replacement
from math import comb, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

# A frustrated ring reduces, on a sign orthant, to the weakest absolute bond.
# More directly, if B is a proposed ground bond pattern, gauging by it
# makes all sums of pairs positive. This means at most one negative bond,
# whose absolute value is below all the others.
tau = .79
z = np.array([.7, -.65, .41, .12])
patterns = np.array([b for b in product((-1, 1), repeat=4) if np.prod(b)==1])


def probability(b):
    mu = z*b
    val = np.prod(ndtr(mu/tau))
    for i, x in enumerate(mu):
        others = np.delete(mu, i)
        def f(r):
            return np.exp(-.5*((r+x)/tau)**2)/tau/sqrt(2*np.pi)*np.prod(ndtr((others-r)/tau))
        inc, err = quad(f, 0., np.inf, epsabs=2e-13, epsrel=2e-13)
        assert err < 1e-11
        val += inc
    return val


p = np.array([probability(b) for b in patterns])
assert abs(p.sum()-1) < 1e-12
W = np.array([[np.prod(b[a]) for b in patterns]
              for a in map(np.array, product((False, True), repeat=4))])
moment = W @ p
assert np.max(abs(W.T @ moment / 16 - p)) < 1e-12
print('ring sectors', len(patterns), 'pair collision %.9f' % (p@p))
for m in (2, 3, 5, 8, 12):
    by_presence = np.sum(1-(1-p)**m)
    by_powers = sum((-1)**(j+1)*comb(m,j)*np.sum(p**j) for j in range(1, m+1))
    assert abs(by_presence-by_powers) < 2e-12
    print('replicas', m, 'expected distinct sectors %.8f' % by_powers)

# k+1 shells force a missing shell even with repetitions or distant marks.
tests = 0
for k in range(1, 8):
    for j in range(k+1):
        for marks in combinations_with_replacement(range(k+3), j):
            if not marks or marks[-1] != k+2:
                continue
            assert any(shell not in marks and max(marks)>shell
                       for shell in range(1, k+2))
            tests += 1
print('low-degree shell patterns checked', tests)
