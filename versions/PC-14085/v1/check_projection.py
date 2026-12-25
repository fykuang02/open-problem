"""Independent tests of the polynomial compression, singular values and (7).

No finite-time fit is used in the proof. The rational arithmetic test uses
infinite sums by a polynomial moment recurrence. Numerical tests use the
rational generating function for the compressed rotation, not a time stepper.
"""
from fractions import Fraction as F
from math import comb, factorial
import mpmath as mp


def check_differences():
    r = F(3, 5)
    z = r*r
    moments = [1/(1-z)]
    for j in range(1, 17):
        moments.append(z/(1-z)*sum(comb(j, i)*moments[i] for i in range(j)))

    def integral(poly, degree):
        # Expand the polynomial in falling factorials, then sum each one.
        a = [poly(i) for i in range(degree+1)]
        value = F(0)
        for i in range(degree+1):
            value += a[0]*z**i/(1-z)**(i+1)
            a = [y-x for x, y in zip(a, a[1:])]
        return value

    def monic(j):
        def p(x):
            # Meixner M_j(x;1,r^2) with leading coefficient 1.
            return (factorial(j)/(1-1/z)**j
                    * sum(comb(j, l)*comb(x, l)*(1-1/z)**l for l in range(j+1)))
        return p

    count = 0
    for j in range(9):
        p = monic(j)
        assert all(integral(lambda x: p(x)*x**k, j+k) == 0 for k in range(j))
        norm = integral(lambda x: p(x)**2, 2*j)
        assert integral(lambda x: x**(2*j), 2*j) == moments[2*j]
        for l in range(1, j+2):
            def term(m):
                diff = sum((-1)**(l-i)*comb(l, i)*p(m+i) for i in range(l+1))
                return r**(2*l)*diff**2 * (factorial(m+l)//factorial(m))
            exact = integral(term, 2*j)
            assert exact == norm*comb(j, l)*factorial(l)*(1-z)**l
            count += 1
    print("Exact weighted difference identities:", count, "passed")


def rotation(n, T, alpha):
    # e_j(z) = sqrt(1-r^2) (z-r)^j / (1-r z)^(j+1).
    # The bivariate generating series for <e_i, U e_j> is
    # w(1-r^2)/((1+r s)(1+r u)-w(r+s)(r+u)).
    r = mp.exp(-T/n)
    w = mp.expjpi(2*alpha)
    a, b, c = 1-w*r*r, r*(1-w), r*r-w
    A = mp.matrix(n)
    for i in range(n):
        for j in range(n):
            value = w*(1-r*r) if i == j == 0 else 0
            if i:
                value -= b*A[i-1, j]
            if j:
                value -= b*A[i, j-1]
            if i and j:
                value -= c*A[i-1, j-1]
            A[i, j] = value/a
    return A


def checks():
    mp.mp.dps = 70
    print("mpmath", mp.__version__, "decimal precision", mp.mp.dps)
    check_differences()
    n, T = 32, mp.mpf(8)
    Y = mp.eye(n)-rotation(n, T, mp.mpf('0.5'))
    err = abs(mp.exp(-T)*mp.det(Y)*mp.cosh(T/n)**(n*n)-1)
    print("Free point relative error:", mp.nstr(err, 7))
    assert err < mp.mpf('1e-50')
    for alpha in (mp.sqrt(2)-1, mp.mpf(2)/5, mp.mpf(2)/5+mp.sqrt(2)/10**8):
        A = rotation(n, T, alpha)
        I = mp.eye(n)
        Y = I-A
        s = list(reversed(list(mp.svd(Y, compute_uv=False))))
        rho = mp.mpf('0.91')
        Q = Y*(I-rho*A)**-1
        y = list(reversed(list(mp.svd(Q, compute_uv=False))))
        tol = mp.mpf('1e-50')
        assert y[-1] <= 2/(1+rho)+tol
        assert all(a/(a+1-rho)-tol <= b <= a/(1-rho)+tol for a, b in zip(s, y))
        w = mp.expjpi(2*alpha)
        power = I.copy()
        for j in range(1, 7):
            power = power*A
            tr = mp.fsum(power[i, i] for i in range(n))
            assert abs((1-w**j)*tr) <= 2*j+1+tol
        print("alpha", mp.nstr(alpha, 14), "min singular value", mp.nstr(s[0], 10),
              "finite n log loss", mp.nstr(T-mp.log(abs(mp.det(Y))), 12))
    print("PASS. Finite n only. These checks do not estimate the asymptotic rates.")


if __name__ == "__main__":
    checks()
