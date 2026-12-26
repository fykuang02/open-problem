"""Rational certificate. The optional-looking small system test is run by default."""
from fractions import Fraction as F
from itertools import product
import numpy as np


def certificate():
    N = 200
    gain, prev, margin = F(0), F(0), F(1)
    before = 0
    for j in range(1, 111):
        t = F(j, 500)
        p = F(1601, 1000)*t
        A, B = p.numerator, p.denominator
        def passes(k):
            return (k*B > N*A and
                    k**k*(N-k)**(N-k)*B**N > (2*N)**N*A**k*(B-A)**(N-k))
        k = next(k for k in range(before, N) if passes(k))
        assert not passes(k-1) and k >= before
        q = F(k, N)
        margin = min(margin, q**k*(1-q)**(N-k) / (2**N*p**k*(1-p)**(N-k))-1)
        z = F(497, 1000)*t**2
        val = z/(1+2*z)
        gain += (val-prev)*(1-q)**3/F(48, 25)
        prev, before = val, k
        if j in [1, 10, 25, 50, 75, 100, 110]:
            print('j', j, 'threshold numerator', k, 'gain %.10f' % float(gain))
    assert gain > F(272, 10**6)
    assert margin > 0
    assert 2*F(50013, 100000)-gain < 1-F(12, 10**6)
    print('exact checks passed, minimum multiplicative excess %.8f' % float(margin))


def tiny_model():
    # Test the conditioned two-spin normalization on a dense example.
    n = 5
    states = np.array(list(product([-1, 1], repeat=n)))
    J = np.sin(np.add.outer(np.arange(n), np.arange(n)) + 0.4)/8
    np.fill_diagonal(J, 0)
    h = np.linspace(-1, .6, n)
    p = np.exp(states @ h+np.sum((states @ J)*states, axis=1)/2)
    p /= p.sum()
    m = np.tanh(states @ J+h)
    v = 1-m**2
    f = np.sin(np.arange(len(p))*1.59)
    diff = np.empty_like(v)
    P = np.zeros((len(p), len(p)))
    for u, row in enumerate(states):
        for i in range(n):
            mask = 1 << (n-1-i)
            a, b = u | mask, u & ~mask
            diff[u, i] = (f[a]-f[b])/2
            P[u, a] += (1+m[u, i])/(2*n)
            P[u, b] += (1-m[u, i])/(2*n)
    D = (states-m)*diff
    assert np.max(abs(p@P-p)) < 1e-13
    assert np.max(abs(D.sum(axis=1)-n*(f-P@f))) < 1e-13
    assert np.max(abs(p@(D*D)-p@(v*diff*diff))) < 1e-13
    a = v*diff
    assert np.max(abs(a*a*(np.cosh(states @ J+h)**2)-v*diff**2)) < 1e-13
    print('five-spin normalization identities passed')


if __name__ == '__main__':
    certificate()
    tiny_model()
