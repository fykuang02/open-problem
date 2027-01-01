"""Finite consistency tests for the deep-barrier calculation. Run with mpmath."""
import mpmath as m


def roots(F):
    # Sorted roots of x^3 + F x^2 - 2x - F by the trigonometric formula.
    R = m.sqrt(m.mpf(2) / 3 + F**2 / 9)
    theta = m.acos((F / 3 - 2 * F**3 / 27) / (2 * R**3)) / 3
    return sorted(2 * R * m.cos(theta + 2 * j * m.pi / 3) - F / 3 for j in range(3))


def modes(a, H, w, reduced=False):
    b = 1 - a
    aa, bb = roots(H / (a * w)), roots(H / (b * w))
    x = [aa[0], aa[1], -bb[1], -bb[0], aa[2], -bb[2]]
    E = [m.exp(-w * z * abs(y)) for z, y in zip([a, a, b, b, a, b], x)]
    if reduced:
        for i in [0, 3, 4, 5]:
            E[i] = m.mpf(0)
    mat = m.matrix(7, 7)
    rhs = m.matrix(7, 1)
    for r in range(3):
        for i in range(6):
            mat[r, i] = (1 if i < 4 else E[i]) * x[i]**r
            mat[r + 3, i] = (E[i] if i < 4 else 1) * x[i]**r
    mat[0, 6] = mat[3, 6] = -1
    mat[6, 1] = rhs[6] = 1
    c = m.lu_solve(mat, rhs)
    k = c[6]
    M = (b - a) * k + sum(sign * c[i] * (1 - E[i]) / (w * abs(x[i]))
                         for i, sign in enumerate([1, 1, -1, -1, 1, -1]))
    if reduced:
        L = lambda y: (1-y/x[4]) * (1-y/x[5])
        P = lambda y: (y-x[0]) * (y-x[3]) / ((x[2]-x[0]) * (x[2]-x[3]))
        k4 = (E[1] * L(x[1]) - E[2] * L(x[2]) * P(x[1])) / (1 - E[2] * L(x[2]) * P(0))
        assert m.fabs(k4/k-1) < m.mpf('1e-52')
    return H * k / (2 * M), k, H * M, E[1]


def propagation(a, H, w):
    # Independent initial-value formulation and its log-w sensitivity.
    # Variables are (u,v,v',j,integral of v), doubled for the derivative.
    U = m.eye(10)
    for dx, force in [(a, H/a), (1-a, -H/(1-a))]:
        A = m.matrix([[-force, 0, -1, -1, 0],
                      [0, 0, 1, 0, 0],
                      [-w*w, w*w, 0, 0, 0],
                      [0, 0, 0, 0, 0],
                      [0, 1, 0, 0, 0]])
        G = m.matrix(10, 10)
        G[:5, :5] = G[5:, 5:] = A
        G[7, 0], G[7, 1] = -2*w*w, 2*w*w
        U = m.expm(dx * G) * U
    A = m.matrix(4, 4)
    B = m.matrix(4, 4)
    I = m.eye(5)
    for r, j in enumerate([0, 1, 2, 4]):
        for i in range(4):
            A[r, i], B[r, i] = U[j, i] - I[j, i], U[j+5, i]
    data = m.lu_solve(A, m.matrix([0, 0, 0, 1]))
    velocity = m.lu_solve(A, -B * data)
    return data[3] / 2, velocity[3] / data[3]


def test():
    m.mp.dps = 100
    a = m.mpf(2) / 7
    print('Matching vs. independent propagation, a=2/7')
    print('H  w  J  d(log J)/d(log w)')
    for H, w in [(32, 4), (32, 32), (32, 128)]:
        H, w = m.mpf(H), m.mpf(w)
        J = modes(a, H, w)[0]
        D = w * m.diff(lambda s: modes(a, H, s)[0], w) / J
        with m.workdps(265):
            exact, deriv = propagation(a, H, w)
            assert abs(J / exact - 1) < m.mpf('1e-48')
            assert abs(D / deriv - 1) < m.mpf('1e-48')
        print(int(H), int(w), m.nstr(J, 13), m.nstr(D, 13))
    print('Fast cancellation test, H=96, a=2/7')
    print('t  k/(q*H*exp(-H/2))  HM  d(log J)/d(log w)')
    H = m.mpf(96)
    for t in map(m.mpf, ['1e-2', '1e-4', '1e-8', '1e-14']):
        w = H / t
        J, k, mass, _ = modes(a, H, w)
        reduced = modes(a, H, w, True)[0]
        assert abs(reduced / J - 1) < m.mpf('1e-52')
        D = w * m.diff(lambda s: modes(a, H, s)[0], w) / J
        assert D < 0
        print(m.nstr(t, 3), m.nstr(k * m.exp(H/2)/(t*t*H), 14), m.nstr(mass, 14), m.nstr(D, 14))
    # The next asymptotic term is O(t), since the fast-rate expansion
    # permits an f^(-3/2) correction to the leading 1/f term.
    assert abs(D+2) < t
    print('Slow root regime, w=64, a=2/7')
    print('z  k/(z*E2)  wM  d(log J)/d(log w)')
    w = m.mpf(64)
    for z in map(m.mpf, ['1e-2', '1e-6', '1e-12']):
        H = w / z
        J, k, mass, E = modes(a, H, w)
        D = w * m.diff(lambda s: modes(a, H, s)[0], w) / J
        assert D < 0
        print(m.nstr(z, 3), m.nstr(k/(z*E), 13), m.nstr(mass*z, 13), m.nstr(D, 13))
    print('All finite checks passed.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    test()
