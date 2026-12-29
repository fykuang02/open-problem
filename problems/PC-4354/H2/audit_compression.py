"""Independent checks of the 41- and 42-mode compression bounds.

Uses check_pairs for CAR primitives and check_energy for the Wick bound.
The local algebra and scalar interval checks here use neither primary
compression verifier. All comparisons are rational, including with -O.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, isqrt

from check_pairs import Z, act, check, gram, orbitals
from check_energy import floor_energy


def local_checks(dense):
    # Four active natural orbitals, two filled, two empty. The active state
    # is (3|01> + 4i|23>)/5, where the labels denote occupied orbitals.
    # Use the Gaussian-integer CAR operations of check_pairs.py.
    psi = {3: Z(3), 12: Z(0,4)}
    full = {k+48: z for k,z in psi.items()}
    p = (9, 9, 16, 16, 25, 25, 0, 0)  # scaled by 25
    if dense:
        rows = list(zip(*orbitals(8, True)))
    else:
        rows = [tuple(Z(int(j == i)) for j in range(8))
                for i in (0,4,1,2,3,5,6,7)]  # includes rank-one and zero sites
    s = sum(z.norm() for z in rows[0])

    def entry(a, b, weights):
        return sum((x*y.bar()*w for x,y,w in zip(a,b,weights)), Z())

    def combine(terms):
        out = {}
        for weight, v in terms:
            for k, z in v.items():
                out[k] = out.get(k, Z()) + z*weight
        return {k:z for k,z in out.items() if z != Z()}

    def field(state, a, b, adj):
        # (l_b^dag l_b - F_bb) l_a + F_ab l_b, or its adjoint.
        # Scale 25*s^(3/2). The active rows need not be orthonormal.
        def op(v, row, dagger):
            return act(v, [z.bar() for z in row], dagger)

        def nb(v):
            return op(op(v,b,False), b, True)

        cubic = op(nb(state),a,True) if adj else nb(op(state,a,False))
        f = entry(a,b,p)
        return combine([(25,cubic), (-entry(b,b,p).a,op(state,a,adj)),
                        (f.bar() if adj else f,op(state,b,adj))])

    def norms(vectors):
        return sum(gram(v,v).a for v in vectors)

    outputs = [[], []]
    total = F(0)
    for x in range(0, 8, 2):
        a,b = rows[x:x+2]
        unscaled = 0
        for adj in (False, True):
            for i,j in ((a,b),(b,a)):
                physical = field(full, i, j, adj)
                projected = {k-48:z for k,z in physical.items() if k//16 == 3}
                active = field(psi, i[:4], j[:4], adj)
                check(projected == active, "compressed fluctuation or adjoint")
                outputs[adj].append(active)
                unscaled += norms([active])
        # S_x = det(P) tr(F) - tr(adj(P) F^2) avoids whitening and roots.
        a,b = a[:4], b[:4]
        unit = (1,)*4
        u,v,w = entry(a,a,unit).a, entry(b,b,unit).a, entry(a,b,unit)
        i,j,k = entry(a,a,p).a, entry(b,b,p).a, entry(a,b,p)
        tr = v*(i*i+k.norm()) + u*(j*j+k.norm()) - 2*(i+j)*(w*k.bar()).a
        actual = F(unscaled, 25**3*s**3)
        check(actual == F(25*(u*v-w.norm())*(i+j)-tr, 25**2*s**3), "local trace")
        y = F(u+v, s)
        t = F(i+j, 25*(u+v)) if y else 0
        check(actual <= y**3*t*(1-t)/4, "local cubic")
        total += actual

    compressed = F(0)
    for i in range(4):
        vectors = [combine((r[i] if adj else r[i].bar(), out)
                           for r,out in zip(rows, outputs[adj])) for adj in (False,True)]
        ai = F(norms(vectors), 25**3*s**4)
        check(0 <= ai <= F(1,4), "diagonal Gram")
        compressed += ai
    check(compressed <= total, "isometric compression")
    print("dense" if dense else "singular", "sum a_i", compressed, "sum S_x", total)


B, lam, h = F(867,1000), F(81,200), F(191741331,10**8)
scale = 1+lam/8
A,C,D,E,K,H = (F(k,10**5) for k in (2640,1270,2344,6181,3385,582))


def phi(y,u):
    return A*(y-u)+C*(y-u)**2+D*y**3+E*y*y*u+K*y*u*u+H*u**3


def local_polynomial():
    for y,u in [(0,0),(2,0),(2,2)]:
        xx,yy,xy = 2*C+6*D*y+2*E*u, 2*C+2*K*y+6*H*u, 2*(E*y+K*u-C)
        check(xx > 0 and yy*xx >= xy**2, "convexity")
    for y in (1,2):
        check(E*y*y > A+2*C*y, "monotone in u")

    # Divide the local gap by y. Its degree in (y,t) is (2,3) on each
    # half. Prove nonnegativity by the Bernstein coefficients on boxes.
    # For y in [l,r], the quadratic control values replace (y,y^2)
    # by ((a+b)/2, ab), with (a,b) = (l,l), (l,r), (r,r).
    def positive(l,r,s,t):
        sign = 1 if t <= F(1,2) else -1
        for a,b in ((l,l),(l,r),(r,r)):
            linear, square = (a+b)/2, a*b
            for x,other in ((s,t),(t,s)):
                m = min(x,1-x)
                value = (A*(1-x) + linear*(C*(1-x)**2-lam*m*m/4)
                         + square*(D+E*x+K*x*x+H*x**3-B*x*(1-x)/4))
                deriv = (-A + linear*(-2*C*(1-x)-lam*m*sign/2)
                         + square*(E+2*K*x+3*H*x*x-B*(1-2*x)/4))
                # Endpoint and adjacent cubic Bernstein coefficient in t.
                if min(value, value+(other-x)*deriv/3) < 0:
                    return False
        return True

    stack = [(F(0),F(2),F(i,2),F(i+1,2)) for i in (0,1)]
    area = leaves = 0
    while stack:
        l,r,s,t = stack.pop()
        if positive(l,r,s,t):
            area += (r-l)*(t-s)
            leaves += 1
        else:
            check(r-l > F(1,2**20), "local gap")
            u,v = (l+r)/2,(s+t)/2
            stack.extend((a,b,c,d) for a,b in ((l,u),(u,r)) for c,d in ((s,v),(v,t)))
    check(area == 2, "rectangle")
    print("local Bernstein leaves", leaves)


def scalar_checks(B,h,scale,phi,limit,r,witness,threshold):
    # For any B/4 <= u <= 1/2, psi(v) <= v/u + u - B/4 by AM-GM
    # on the root branch and comparison at v=B^2/16 on the linear one.
    # Maximize the resulting affine upper bound at one of the v endpoints.
    T, n = 10**16, 2**14

    @lru_cache(None)
    def e(i,j):
        k = min(j, max(i,n//2))
        low = F(min(i*(n-i), j*(n-j)),n*n)
        high = F(k*(n-k), n*n)
        u = max(B/4, F(isqrt(k*(n-k)), n))
        check(B/4 <= u <= F(1,2), "supporting line")
        slope = 1/(u*scale)-h
        return ceil(T*(max(slope*low,slope*high)+(u-B/4)/scale))

    @lru_cache(None)
    def cube(k):
        return ceil(T*phi(2,F(k,n))/scale)

    single = max(e(i,i+1)+ceil(T*phi(1,F(i+1,n))/scale) for i in range(n))
    check(single < limit*T, "single")
    stack = [(0,0,n)]
    area = leaves = pair = 0
    while stack:
        i,j,s = stack.pop()
        bound = e(i,i+s)+e(j,j+s)+cube(i+j+2*s) - (2*T*h*i*j)//(n*n)
        if bound < 2*T*limit:
            pair = max(pair,bound)
            leaves += 1
            area += s*s
        else:
            check(s > 1, "pair")
            stack.extend((i+a,j+b,s//2) for a in (0,s//2) for b in (0,s//2))
    check(area == n*n, "square")
    base = floor_energy(h,witness)
    check(base-r*limit/256 > threshold > -F(7601,10000), "energy arithmetic")
    print(r, "modes: single", F(single,T), "pair", F(pair,2*T), "leaves", leaves)


def first_bound():
    z, beta = F(71,200), F(191,200)

    def tangent(y,u):  # y*q(u/y) is affine and increasing in u.
        return beta*z*(1-z)/4*(y+(1-2*z)*(u-y*z)/(3*z*(1-z)))**3

    scalar_checks(beta,F(190466341,10**8),F(1),tangent,F(3606,10000),41,
                  F(1056977155,10**8),-F(759574,10**6))


if __name__ == "__main__":
    local_checks(False)
    local_checks(True)
    first_bound()
    local_polynomial()
    scalar_checks(B,h,scale,phi,F(354,1000),42,
                  F(1004958694,10**8),-F(760025,10**6))
