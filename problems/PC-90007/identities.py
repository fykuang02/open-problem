"""Finite algebra diagnostics. No finite-size scaling or phase inference."""
import math
import numpy as np


def gate_test():
    sx, sy, sz = (np.array(m, dtype=complex) for m in
                  ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]))
    eye = np.eye(2)
    pauli = [sx, sy, sz]
    kron = np.kron
    s = np.array([0, 1, -1, 0], complex) / math.sqrt(2)
    q = np.outer(s, s)
    p = np.eye(4)-q
    tp = [kron(x, eye)@s for x in pauli]
    D = [(kron(x, eye)-kron(eye, x))/2 for x in pauli]
    swap = np.eye(16).reshape(4,4,16).transpose(1,0,2).reshape(16,16)

    def regroup(x):
        return x.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)

    def sigma(x):
        return np.linalg.svd(regroup(x), compute_uv=False)

    largest = 0
    for sign in (1, -1):
        for U in (-9, -4, -0.25, 0, 0.25, 4, 9):
            coeff = [-sign, -sign, U/2]
            A = max(1, abs(U)/4)+abs(U)/4
            C = 2+abs(U)/2
            ss = kron(s, s)
            W = sum(c*kron(x,x) for c,x in zip(coeff, tp))
            R = sum(c*np.outer(x, x.conj()) for c,x in zip(coeff, tp))
            mark = sum(c*kron(op,op) for c,op in zip(coeff, D))
            axis = [kron(x,x) for x in [eye]+pauli]
            weight = sum(abs(np.vdot(x, R))/4 for x in axis)
            errors = [abs(weight-A),
                      abs(sigma(ss).sum()*max(sigma(W))-C),
                      abs(sigma(W).sum()*max(sigma(ss))-A),
                      np.linalg.norm(mark @ kron(q,p) - swap @ kron(q,R)),
                      np.linalg.norm(mark @ kron(q,q) - np.outer(W, ss.conj())),
                      np.linalg.norm(mark @ kron(p,p) - np.outer(ss, W.conj()))]
            largest = max(largest, *errors)
    assert largest < 1e-11
    print(f"14 doubled gates, largest error {largest:.4g}")


def chebyshev_test():
    for m in [2, 5, 10, 30, 100]:
        h = np.arange(m+1)
        nodes = (1+m**(-2)+(1-m**(-2))*np.cos(np.pi*h/m))/2
        # Barycentric weights of the Chebyshev extrema, independently
        # tested below on every monomial through degree m.
        weights = (-1.)**h / nodes
        weights[[0, -1]] /= 2
        weights /= weights.sum()
        observed = np.abs(weights).sum()
        assert abs(observed-math.cosh(2*m*math.atanh(1/m))) < 1e-11
        assert max(abs(weights @ nodes**i) for i in range(1,m+1)) < 1e-12
        # q_h = m*nodes/(K*R), hence the quantity below equals
        # K*R times the second absolute moment sum in (G5).
        scaled = m*(np.abs(weights) @ nodes)
        assert scaled <= 2*observed
        print(f"m={m:3d}, absolute sums {observed:.9g}, scaled {scaled:.9g}")


def cover_test():
    # Sum first-cover densities over lengths using the number of words
    # ending in a new site. Check slit substitution and finite prefactor.
    pts, w = np.polynomial.legendre.leggauss(120)
    for L in [4, 8, 16]:
        for h, s in [(0.01, 0.6), (0.2, 0.8), (2, 0.96)]:
            A = math.atanh(s)
            m0 = 2-2*A/s-math.log1p(-s*s)
            D = (A+2*np.pi*h)*math.exp(-m0)/s-1
            b = math.log1p(1/D)
            a = b*math.exp(-m0)
            y = s*(1+pts)/2
            x = a/(1-y*y)
            M = a*A/s
            assert abs(w @ np.log(x)/2 - math.log(b)) < 1e-12
            assert abs(w @ x/2 - M) < 1e-12
            Z = 2*s/a
            mass = L*math.exp(-b)*(-math.expm1(-b))**(L-1)
            counts = [1]+[0]*(L-1)
            total = 0.0
            for n in range(160):
                total += counts[-1]*math.exp(-L*b)*b**n/math.factorial(n)
                counts = [0]+[k*counts[k]+(L+1-k)*counts[k-1] for k in range(1,L)]
            assert abs(total/mass-1) < 1e-12
            eps = Z*b*b*s/(2*math.e)*mass*math.exp(-L*(M-b+4*math.pi*h/Z))
            assert 0 < eps <= 0.5
    print("9 cover densities and slit-weight substitutions passed")


if __name__ == "__main__":
    assert __debug__
    gate_test()
    chebyshev_test()
    cover_test()
