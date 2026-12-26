"""Finite spin trace versus determinant and low-temperature quadrature.
Dimensionless units; the spin values are +1/2, -1/2 and the vacancy has spin 0.
"""
import itertools
from math import pi, sqrt
import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from scipy.special import expit


def direct(length, beta, t, left, right):
    states = list(itertools.product([-1, 0, 1], repeat=length))
    H = np.zeros((len(states), len(states)))
    for j, c in enumerate(states):
        H[j, j] = np.count_nonzero(c) * np.log(2) / beta
        for k in range(length - 1):
            if (c[k] == 0) != (c[k+1] == 0):
                d = list(c)
                d[k], d[k+1] = d[k+1], d[k]
                H[states.index(tuple(d)), j] = -1
    en, V = np.linalg.eigh(H)
    p = np.exp(-beta * en)
    p /= p.sum()

    def spin(x):
        return V.T @ np.diag(np.array(states)[:, x]*0.5) @ V

    prod = spin(right) * spin(left).T
    cos = np.cos(t * (en[:, None]-en))
    return np.array([np.sum(cos * prod * np.sqrt(p[:, None]*p)),
                     np.sum(cos * prod * p[:, None])])


def determinant(length, beta, t, left, right):
    h = -np.diag(np.ones(length-1), 1)
    en, V = np.linalg.eigh(h + h.T)

    def ev(s):
        return (V * np.exp(s*en)) @ V.T

    E = ev(-beta/2)
    Z = np.linalg.det(np.eye(length) + E @ E)

    def spin(time):
        a, b = ev(1j*time), ev(-1j*time)
        def one(z):
            def D(i, j):
                p = np.diag(np.exp(z*(np.arange(length) <= i)))
                q = np.diag(np.exp(-z*(np.arange(length) <= j)))
                return np.linalg.det(np.eye(length) + E@a@p@b@E@q)/Z
            return ((D(right, left)-D(right-1, left)
                     -D(right, left-1)+D(right-1, left-1))
                    / (4*(1-np.exp(-z))*(1-np.exp(z))))
        return np.mean([one(-0.35+2j*pi*j/16) for j in range(16)])
    mid = spin(t)
    sym = 0.5*(spin(t+0.5j*beta)+spin(t-0.5j*beta))
    return np.array([mid, sym])


def ray(beta, u):
    # half filling of spinless charge, xi=0
    alpha = np.arcsin(u/2)
    def calc(s):
        def fun(k):
            v = 2*np.sin(k)
            w = 2*beta*np.cos(k)
            d = u-v
            a = s if d >= 0 else -s
            ell = np.logaddexp(0., w+a)-np.logaddexp(0., w)
            return np.array([abs(d)*ell, d*expit(w+a),
                             -v*np.sign(d)*ell])
        return quad_vec(fun, -pi, pi, points=[-pi/2, alpha, pi/2, pi-alpha],
                        epsabs=1.e-11, epsrel=1.e-10)[0]/(2*pi)
    s = brentq(lambda y: calc(y)[1], -50, 0)
    G, _, B = calc(s)
    return -G, B, s



def finite_ray(beta, t, x, width, points):
    """Open chain, midpoint and one boundary. Exact Fourier coefficient in exact arithmetic."""
    n = 2*width+1
    left = width
    right = left+x
    _, _, s = ray(beta, x/t)
    k = np.arange(1, n+1)*(pi/(n+1))
    en = -2*np.cos(k)
    S = np.sqrt(2./(n+1))*np.sin(np.outer(np.arange(1, n+1), k))
    f = expit(-beta*en)
    T = S * np.exp(-1j*t*en)
    p = [T[:i+1].conj().T@T[:i+1] for i in [right, right-1]]
    q = [S[:i+1].T@S[:i+1] for i in [left, left-1]]
    values = []
    assert points > n
    z = s+2j*pi*np.arange(points)/points
    y = np.expm1(z)
    for mode in [0, 1]:
        result = np.zeros(points, complex)
        for i, P in enumerate(p):
            for j, Q in enumerate(q):
                # D=exp(-z rank Q) det(I+(exp(z)-1)K)
                if mode == 0:
                    K = np.sqrt(np.outer(f, f))*P+np.sqrt(np.outer(1-f, 1-f))*Q
                    lam = np.linalg.eigvalsh(K)
                else:
                    K = f[:, None]*P+(1-f[:, None])*Q
                    lam = np.linalg.eigvals(K)
                rank = left+1-j
                # Avoid a large prefactor by absorbing exp(-z) in the largest factors.
                lam = lam[np.argsort(-lam.real)]
                terms = 1+y[:, None]*lam
                terms[:, :rank] *= np.exp(-z[:, None])
                result += (-1)**(i+j)*np.prod(terms, axis=1)
        values.append(np.mean(result/(4*y*np.expm1(-z))))
    return values[0].real, values[1].real/values[0].real


if __name__ == "__main__":
    for L, beta, t, i, j in [(4, 1.1, 1.6, 1, 3), (5, 1.7, 2.2, 1, 1)]:
        a = direct(L, beta, t, i, j)
        b = determinant(L, beta, t, i, j)
        assert max(abs(a-b)) < 2.e-11
        print("L=%d F=%.9f C=%.9f agreement < 2e-11" % (L, *a))
    for beta in [6, 10, 20, 40]:
        r = brentq(lambda u: beta*ray(beta, u)[1]-pi, 1./beta, 4./beta)
        I, B, s = ray(beta, 3.4/beta)
        print("beta=%2d scaled node=%.7f beta*rate=%.7f ratio=%.7f"
              % (beta, beta*r, beta*I, np.cos(beta*B/2)))
    assert abs(beta*r-sqrt(8)) < 0.02
    assert abs(s+pi*3.4/2) < 0.05
    assert np.cos(beta*B/2) < 0
    print("scaled limiting node %.7f, scaled rate at 3.4 %.7f"
          % (sqrt(8), pi*3.4**2/8))
    print("finite-ray test beta=5, u=0.7")
    for t in (10, 20, 30, 40):
        F, R = finite_ray(5., t, 7*t//10, 3*t+14, 512)
        G, U = finite_ray(5., t, 7*t//10, 3*t+26, 601)
        assert abs(F/G-1) < 2.e-4 and abs(R-U) < 2.e-4
        assert F > 0 and (R > 0 if t == 10 else R < 0)
        print("t=%d F=%.6e C/F=%.6f" % (t, F, R))
    rate, B, _ = ray(5., 0.7)
    print("predicted asymptotic I=%.6f C/F=%.6f" % (rate, np.cos(5.*B/2)))
