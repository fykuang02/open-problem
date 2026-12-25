"""Small-matrix cross-check of the exact continuity and derivative formulas.

NumPy required. The tests target algebra and constants, not transport exponents.
"""
from itertools import combinations
import numpy as np

L = 6
dim = 2**L
I = np.eye(2)
xyz = [np.array(m)/2 for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]


def site(j, m):
    out = np.eye(1)
    for n in range(L):
        out = np.kron(out, m if j == n else I)
    return out


X, Y, Z = [[site(j, m) for j in range(L)] for m in xyz]
pairs = list(combinations(range(L), 2))
A = {(i, j): X[i]@Y[j]-Y[i]@X[j] for i, j in pairs}
P = {(i, j): X[i]@X[j]+Y[i]@Y[j]+Z[i]@Z[j] for i, j in pairs}


def test(k, delta, q, radius, dressed=False):
    f = lambda r: (np.sinh(k)/np.sinh(k*r))**2 if k else r**(-2-delta)
    def g(r):
        return (5/6 - np.log(r)/(2*r)) if dressed else 0.
    def h(r):
        return k/np.tanh(k*r) if k else 1/r + delta*g(r)
    u = lambda i,j: np.exp(.5j*q*(i+j))*np.sinc(q*(j-i)/(2*np.pi))
    w = lambda i,j: u(i,j)*max(0, 1-(j-i)/radius)
    H = sum(f(j-i)*P[i,j] for i,j in pairs)
    dot = lambda B: 1j*(H@B-B@H)
    N = sum(np.exp(1j*q*i)*Z[i] for i in range(L))
    K = sum((j-i)*f(j-i)*u(i,j)*A[i,j] for i,j in pairs)
    Q = sum(h(j-i)*w(i,j)*A[i,j] for i,j in pairs)
    coeff = np.zeros(L, complex)
    for i,j in pairs:
        z = f(j-i)*h(j-i)*w(i,j)/2
        coeff[i] += z
        coeff[j] -= z
    expr = sum(coeff[i]*Z[i] for i in range(L))
    norm2 = np.vdot(coeff, coeff).real / L
    for i,j,l in combinations(range(L), 3):
        a,b,c = j-i,l-j,l-i
        def edge(a, b, wa, wb):
            defect = (c**(-delta)-a**(-delta))/(a*b*c) if not k else 0
            if dressed:
                defect += delta*(f(c)*(g(a)+g(b))+f(a)*(g(c)-g(b)))
            return (f(c)*h(a)*(wa-wb) + f(a)*h(c)*(w(i,l)-wb) + defect*wb)
        vi = edge(a,b,w(i,j),w(j,l))
        vl = -edge(b,a,w(j,l),w(i,j))
        vj = -vi-vl
        expr += vi*Z[i]@P[j,l] + vj*Z[j]@P[i,l] + vl*Z[l]@P[i,j]
        norm2 += (abs(vi)**2+abs(vj)**2+abs(vl)**2)/(8*L)
    dQ = dot(Q)
    errors = [np.max(np.abs(dot(N)-1j*q*K)), np.max(np.abs(dQ-expr)),
              abs(4*np.vdot(dQ,dQ).real/(dim*L)-norm2)]
    if not np.isfinite(errors).all() or max(errors) > 1e-12:
        raise ArithmeticError(errors)
    print(f"L={L}, kappa={k}, delta={delta}, q={q}, R={radius}, dressed={dressed}: all three errors < 1e-12")


if __name__ == "__main__":
    test(.13, 0, .41, 4)
    test(.6, 0, -.2, 9)
    test(0, .27, .41, np.inf)
    test(0, 0, 0, np.inf)
    test(.24, 0, .19, np.inf)
    test(0, .086, .37, np.inf, dressed=True)
