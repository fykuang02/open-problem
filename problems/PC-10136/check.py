"""Finite-volume and Airy-kernel tests for PC-10136. Needs NumPy and SciPy."""
import numpy as np
from scipy.special import airy, jv, expit
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss


def assert_near(a, b, atol=2e-11):
    assert np.max(np.abs(a-b)) < atol


def xy(n, mu):
    h = np.diag(np.full(n, mu))
    h -= np.eye(n, k=1)+np.eye(n, k=-1)
    return h


def lift(h):
    n = len(h)
    H = np.zeros((2**n,)*2, float)
    for v in range(2**n):
        H[v, v] = sum(h[i, i] for i in range(n) if (v >> i) & 1)
        for i in range(n-1):
            if (v >> i) & 3 in (1, 2):
                H[v ^ (3 << i), v] = h[i, i+1]
    return H


def verify_regulator(n=6, mu=.55, beta=1.7, time=1.6):
    h = xy(n, mu)
    fac = expm(-.5*beta*h)
    U = expm(1j*h*time)
    r = np.where(np.arange(n) < 2, -1., 1.)
    s = np.where(np.arange(n) >= 4, -1., 1.)
    R = (U*r) @ U.conj().T
    S = np.diag(s)
    a = S @ R
    norm = np.eye(n) + fac @ fac
    p = np.linalg.det(np.eye(n)+fac@a@fac@a.conj().T)/np.linalg.det(norm)
    q = np.linalg.det(np.eye(n)+fac@a@fac@a)/np.linalg.det(norm)

    def parity(signs):
        return np.diag([np.prod([signs[i] for i in range(n) if (v >> i) & 1])
                        for v in range(2**n)])

    H = lift(h)
    D = expm(-.5*beta*H)
    U = expm(1j*time*H)
    A = U @ parity(r) @ U.conj().T
    B = parity(-s)  # actual left string, differs from right by total parity
    C = A@B-B@A
    true = np.trace(D@C.conj().T@D@C)/np.trace(D@D)
    assert_near(true, 2*(p.real-q.real))
    print('regulated parity commutator n=6 %.10f' % true.real)

    f = expit(-beta*mu)
    overlap = (np.eye(n)-S) @ (np.eye(n)-R) / 4
    b = np.linalg.svd(overlap, compute_uv=False)**2
    assert_near(np.linalg.det((1-f)*np.eye(n)+f*a@a),
                np.prod(1-16*f*(1-f)*b*(1-b)))
    print('principal-angle identity passed')


def check_strings(n=4):
    def bits(q):
        return [(q >> i) & 1 for i in range(n)]
    def gauge(a, b):
        return (-1)**sum(a[i]*b[j] for i in range(n) for j in range(i+1, n))
    for v in range(2**n):
        for w in range(2**n):
            a, b = bits(v), bits(w)
            r = gauge(a, b)
            for j in range(n):
                assert r*gauge(a, bits(w ^ (1 << j))) == (-1)**sum(a[:j])
            for i in range(n-1):
                assert r*gauge(bits(v ^ (3 << i)), b) == (-1)**b[i+1]
                assert r*gauge(a, bits(w ^ (3 << i))) == (-1)**a[i]
    print('string twists: all 256 configurations passed')


def thermal_edge():
    from scipy.linalg import eigh_tridiagonal
    beta, mu = 1.7, .55
    cut_errors = []
    for t in [8, 16, 32, 64]:
        n = 8*t+40
        j = np.arange(n)-n//2+t
        en, vs = eigh_tridiagonal(np.full(n, mu), -np.ones(n-1))
        S = np.sign(j-2*t+.5)
        r = -np.sign(j+.5)
        unit = (vs*np.exp(1j*t*en))@vs.T
        D = (vs*np.exp(-beta*en/2))@vs.T
        a = (S[:, None]*unit*r) @ unit.conj().T
        norm = np.logaddexp(0, -beta*en).sum()

        def ratio(mat):
            sign, log = np.linalg.slogdet(np.eye(n)+mat)
            return sign*np.exp(log-norm)

        d = ratio(((D*S)@D)*S)
        z = D@a@D
        T = ratio(z@a.conj().T)
        U = ratio(z@a)
        print('t', t, 'd^2 %.10f T %.10f ratio %.10f' %
              (d*d, T.real, (T-U).real/d**2))
        assert abs(T.imag) < 1e-8
        cut_errors.append(abs(T.real-d*d))
    assert all(a > b for a,b in zip(cut_errors, cut_errors[1:]))
    assert cut_errors[-1] < .001


def factor(H, f):
    s = np.linalg.svd(H, compute_uv=False)**2
    return 1-np.prod(1-16*f*(1-f)*s*(1-s))


def edge():
    f = expit(-1.7*.55)
    u, w = leggauss(90)
    u, w = (u+1)*7, w*7
    H = airy(np.add.outer(u, u))[0]*np.sqrt(np.outer(w, w))
    limit = factor(H, f)
    print('Airy 1-det at s=0 %.10f' % limit)
    errors = []
    for t in [64, 512, 4096, 13824]:
        # Left j <= -1, right k >= x. Hankel indices start at x+1.
        k = np.arange(int(np.ceil(14*t**(1/3))))
        vals = jv(2*t+1+np.arange(2*len(k)), 2*t)
        finite = factor(vals[np.add.outer(k, k)], f)
        errors.append(abs(finite-limit))
        print('t', t, 'Bessel 1-det %.10f' % finite)
    assert errors[3] < errors[2] < errors[1] < errors[0] and errors[-1] < 1e-4


if __name__ == '__main__':
    check_strings()
    verify_regulator()
    thermal_edge()
    edge()
