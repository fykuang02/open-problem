"""Finite arithmetic checks for the PC-90693 draft. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt


def require(test, context):
    if not test:
        raise ArithmeticError(context)


def tangent(nmax):
    t = [F(1)]
    for n in range(1, nmax + 1):
        t.append(sum(t[i] * t[n - 1 - i] for i in range(n)) / (2*n+1))
    return t


def derivative_checks(t):
    # P_{n+1}=(1-r^2)P_n'-2rP_n
    p = [1]
    for n in range(1, 12):
        q = [0] * (n + 1)
        for i, a in enumerate(p):
            if i:
                q[i-1] += i * a
            q[i+1] -= (i+2) * a
        p = q
        if n < 3:
            continue
        if n == 3:
            require(p == [0, 16, 0, -24], p)
            # Inside [0,1] the stationary point has r^2 = 2/9.
            require(F(2,9) * (16-24*F(2,9))**2 < 64, n)
            bound = 8
        elif n == 4:
            require(p == [16, 0, -120, 0, 120], p)
            require(abs(16-120*F(1,4)) <= 16, n)
            bound = 16
        elif n <= 10:
            b = [sum(F(p[i]*comb(j,i), comb(n,i)) for i in range(j+1))
                 for j in range(n+1)]
            for i in range(n+1):
                val = comb(n,i)*sum(b[j]*comb(i,j)*(-1)**(i-j) for j in range(i+1))
                require(val == p[i], (n,i,val))
            bound = max(map(abs, b))
        else:
            bound = factorial(n+1)
        require(bound**2 / (factorial(2*n+1)*t[n]) <= F(4,17), (n,bound))
    # 8(2n+2)(2n+3)-25(n+2)^2 at n=11+t is 7t^2+134t+575.
    for k in range(3):
        n = 11+k
        require(8*(2*n+2)*(2*n+3)-25*(n+2)**2 == 7*k*k+134*k+575, k)
    print("Fourier derivative constants through n=11 and quadratic tail pass")


def algebra_checks(t):
    for k in range(200):
        def partial(j):
            return F(4*j*(4*j+1), (2*j+3)*(2*j+5))
        b = F(60*(2*k+1), (2*k+3)*(2*k+5)*(2*k+7))
        require(partial(k+1)-partial(k) == b, k)
        require(k*k*b <= F(15,4)*partial(k), k)
    def lower(x):
        return sum(x**k/factorial(k) for k in range(17))
    def upper(x):
        return lower(x)+x**17/factorial(17)/(1-x/18)
    require(upper(F(1)) < F(30,11), "cutoff")
    require(upper(F(22,7)) < F(259,11), "edge tail")
    require(lower(F(13,16)) > F(9,4), "log")
    u = F(11,30)
    require(F(41,30)+F(3,4)*F(13,16)+u*(F(3,4)/(9-u)-F(1,27))<2, "tail constant")
    require(u*(2+F(3,4))>1 and lower(F(3))>10, "edge split")
    for m in range(2,200):
        X = F(m**5+m**4, m**2*(m**5+m**2))
        Y = F(m**5+m**6, m**4*(m**5+m**2))
        require((1-X)**2 <= 1-Y and Y <= X, m)
    require(F(84,85)*F(201,200)<1-F(7,17*201), "comparison n=3")
    require(F(2,5)*t[3]/t[4] == F(153,155) and 153*201 < 155*200, "comparison all n")
    require(sum(F(8)**j/factorial(j) for j in range(16)) > 2000, "illustrative log")
    require(F(16,4000)<F(1,201), "illustrative rho")
    require(F(600*597,2000**2)>F(252,17*201), "illustrative crossing")
    for n in range(3, 81):
        for m in range(2, 101):
            bn, b2 = comb(2*n+1+m,m), comb(5+m,m)
            require(7*bn >= (5*n-3)*b2, (n,m))
            if m==2:
                require(7*bn-(5*n-3)*b2 == 14*(n-2)*(n-3), (n,m))
            require((bn-F(n,2)*b2)*F(10,11) >=
                    (bn-F(n+1,3)*b2)/2 > 0, (n,m))
    print("Tail, comparison, and elementary bonus coefficient checks pass")


def graph_moments(V, edges, nmax):
    # Edge label w is exp(2 K_e), the weight of aligned vs. opposite signs.
    masses = {}
    for spin in product((-1,1), repeat=V):
        weight = 1
        for i,j,w in edges:
            if spin[i] == spin[j]:
                weight *= w
        m = sum(spin)
        masses[m] = masses.get(m,0) + weight
    Z = sum(masses.values())
    raw = [F(sum(w*m**k for m,w in masses.items()), Z) for k in range(2*nmax+3)]
    c = [F(0)]
    for k in range(1, len(raw)):
        c.append(raw[k] - sum(comb(k-1,j-1)*c[j]*raw[k-j] for j in range(1,k)))
        if k%2:
            require(c[-1]==0, (edges,k))
    return [a/V for a in c]


def graph_checks(t):
    cases = [
        (4, []),
        (2, [(0,1,2)]),
        (3, [(0,1,2),(1,2,3),(2,0,5)]),
        (5, [(0,1,2),(2,3,17)]),
        (6, [(i,(i+1)%6,i+2) for i in range(6)]),
        (8, [(i,i^d,2) for i in range(8) for d in (1,2,4) if i<i^d]),
    ]
    for V,edges in cases:
        c = graph_moments(V, edges, 16)
        a2, x2 = -2*c[2]/c[4], c[2]*c[6]/(4*c[4]**2)
        require(x2 >= 1, edges)
        d = 10**40
        k = isqrt(x2.numerator*d*d//x2.denominator)
        xhi = F(k,d) if F(k,d)**2 == x2 else F(k+1,d)
        require((xhi-F(1,d))**2 < x2 <= xhi**2, edges)
        qhi = 1-1/xhi
        # f(rho) >= 2 rho, d_2(u) >= 4u, hence u_rho <= qhi/8.
        # D_n <= (1-u)^(-2n-2), D_0 >= 1+2u. Bound the whole bonus from above.
        uhi = qhi/8
        for n in range(1,17):
            H = a2**n * (-1)**n * c[2*n+2] / (factorial(2*n+1)*t[n]*c[2])
            if n<=2:
                require(H == (1 if n==1 else x2), (edges,n))
                continue
            ehi = (1-uhi)**(-2*n-2)-1-(2*n+2)*uhi
            rhs = xhi**n*(1-F(7,17)*qhi+ehi)
            require(H >= rhs, (edges,n,float(H),float(rhs)))
            if not edges:
                require(H == rhs == 1, n)
        print(f"V={V}, E={len(edges)}, A={4*x2} passes n=3,...,16")


if __name__ == "__main__":
    t = tangent(16)
    derivative_checks(t)
    algebra_checks(t)
    graph_checks(t)
