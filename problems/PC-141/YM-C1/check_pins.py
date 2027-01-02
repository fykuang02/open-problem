"""Exact scalar comparisons for the pinned extension of Shen #15961.

Run with python -BS check_pins.py. The one-spin enclosures and the walk
counts for the marginal are inputs from the revision linked in pinned.md.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

a, y, v1, v2 = map(F, (".7264", ".99965", ".30835", ".31205"))
s, rho = a*a, y*y
b = 9*s/4
r = rho/b
c, k, R = F("1.302"), F("1.015"), F(17, 3)
theta, delta, eps, tau = map(F, (".436", ".512", ".162", ".007"))
h, alpha = 1-delta*eps, delta*(1-theta)
P = F(".47") * F(".156")**2 * s
Z = F(".009")*P + F(".47")*F(".017")*F(".0048")*s*s


def f(x):
    return x/(12/s + k*(17*x/12 - F("1.151") + (F("5.94")+F(".151")*R)/x))


def pinned():
    assert 0 < theta < 1 and 0 < delta < 1 and 0 < h < 1
    assert 36*s < 19 and 0 < r < 1 and 0 < y < 1
    assert v1 < v2 and v1+eps >= F(".47")
    assert F(9,4)*(v1-6*tau)*r > F(".47")
    assert F(9,4)*(v1-6*tau)*r*r > F(".423") and F(".191")/r < v2-6*tau
    # Boundary or w <= 5. The fixed-shift scalar estimate uses six slots.
    lo, hi = F("2.29"), F("4.5")
    assert F(".53")*hi-F(".09") >= lo
    assert hi/(6*h) < r < F(".9") and 5/(6*h) < F(".909")
    def e(x):
        return F("5.94")-5*x+F(".46")*x*x
    assert max(e(lo), e(R)) < 0 and 12/s > 6*k
    old = lo/(12/s+k*(F("1.46")*lo-1+F("5.94")/lo))
    assert 5*(1-old)/(6*h) < r
    # Interior w >= 5. Check both conditional costs and the mass bound.
    assert 1-f(F("3.09")) < F(".9")
    assert h*(1-f(R))/6 > F(".53")*F(".045")
    for n, eta in ((5, F(".909")), (4, F(".926"))):
        V = F(".53")*n-F(".09")
        A = F("1.5")*n*F(".47")+F(3, 17)
        B = F(".552")*(1-F(1, n))
        g = V/(12/s+k*((1+B)*V+A/V))
        assert 1-g < eta and h*(1-g)/6 > F(".53")*s/12
    # Expected private variance per branch, including frozen neighbors.
    assert F(".75")-F(".838")*F(".9")*v2/r > F(".47")
    assert 27*eps >= 4 and F(".838")*F(".9")*6/(r*theta) < 27*F(".47")
    lam = (f(R)-f(3))/(R-3)
    L, U = lam+F(".045")*F(".53")+F(".010"), lam+F(".00980")
    base = 1-f(R)-F(".03518")
    assert 0 < lam < F(".045")
    assert (base-F(".009")*F("17.1")-F(".017")*s*F(".47"))*h/6 > L+4*Z
    assert base-4*Z+F(".47")*lam*(1-2*r)/c > 20*F(".75")*Z/F(".47")
    assert U*tau > Z
    M = base-20*Z+U*(4*v1+v2)+F(".47")*lam*(1-r)/c
    assert 6*(U+27*Z) < alpha*M and M < r
    print("Mass margins", float(r-M), float(alpha*M-6*(U+27*Z)))
    assert 20*F(".75")*P/F(".47") < 1 and P < tau
    for n, eta, v, loss in ((5, F(".909"), v1, F("3.15")),
                            (4, F(".926"), v2, F("2.6"))):
        Q = F(".0214")*eta*s/r
        C = F(".13015")-F(".0006")*loss
        assert C > 0 and C+Q*(6+15*(v1+v2)-90*P) < v
        assert Q*(1-20*P)-F(".0012")*loss/n > tau
        assert 30*Q*(1+27*P) < theta
        print("Moment margin", n, float(theta-30*Q*(1+27*P)))
    assert F(9,4)/h < F("1.57")**2


def exp_upper(x):
    assert 0 <= x < 28
    head = sum(x**j/factorial(j) for j in range(27))
    return head+x**27/(factorial(27)*(1-x/28))


def marginal():
    # Ordered-turn counts and 16-step maximum from Shen #15961, base.md.
    counts = {4: (1, 0, 1, 0), 6: (1, 7, 4, 5), 8: (101, 65, 93, 73),
              10: (1488, 1569, 1724, 1523), 12: (37201, 36164, 38737, 35612),
              14: (851104, 843970, 872648, 839574),
              16: (20618029, 20517333, 20923773, 20453245)}
    M, t, p = 104962792, F(".18442"), F(".545")
    d = 4*(1+s/24)/9
    u, z = (1+d)/2, 25*t*t
    assert 0 < z < 1 and F(11, 420) < p**6
    assert (2*(1+s/24)/3)**3 < d < 1
    A = 12*M*t**16*z/(1-z)
    B = A*(16+2/(1-z))
    tail_factor = (6*p+8*u+2*u/18)/15
    growth, marked = [A*tail_factor]*4, [B*tail_factor]*4
    for n, row in counts.items():
        Pn = row[0]+4*row[1]
        Xn = 2*row[1]+row[2]+2*row[3]
        V = 2*Pn+4*Xn
        A += 2*t**n*V
        B += 2*t**n*n*V
        for j, total in enumerate((2*Pn, Pn+Xn, 2*Xn, 2*Xn)):
            cost = p*V+2*(u-p)*total-2*(2*u-p-2*u/n)*row[j]
            assert cost >= 0
            growth[j] += 2*t**n*cost
            marked[j] += 2*t**n*n*cost
    L, D = max(growth), max(marked)
    # Enclose q_4 via q_j=1/(j+s*q_{j+2}) and 0 <= q_20 <= 1/20.
    lo, hi = 0, F(1, 20)
    for j in range(18, 3, -2):
        lo, hi = 1/(j+s*hi), 1/(j+s*lo)
    assert a*hi*exp_upper(L) < t and 0 < D < 1
    H = 4*B/(1-D)
    assert A < F(".05851") and H < F("5.128")
    print("Marginal upper bounds A and H", float(A), float(H))


def lift():
    A, H = F(".05851"), F("5.128")
    z = 4*A
    G = F(28, 15)*(3-z+z*z/2-z**3/6)-H
    assert G > F("0.08") and 4+1/G < 17
    assert exp_upper(12*a) < 6200
    assert F(1,3) < F(".58")**2
    d = 1-y
    # exp(8) > 1/(1-y), so the distinct-visit series is below 8.
    assert d*sum(F(8**i,factorial(i)) for i in range(26)) > 1
    assert (8-y)/y**2 < 8 and 8/d < 152**2
    DF = 3100*(1+6*a*F("1.57")*F(".58")*152)**2
    assert 1+(3*a/2)**2 < F(3, 2)**2
    lift_cost = 12*a*F(".58")*(1+F("2.25")/d)
    D = 2*(DF+17*(1+lift_cost**2))
    print("Invariant curvature lower bound", float(G))
    print("Full HS logarithmic Sobolev bound", float(D))
    assert D < 4*10**10


if __name__ == "__main__":
    pinned()
    marginal()
    lift()
