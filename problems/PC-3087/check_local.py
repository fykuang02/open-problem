"""Exact finite Hubbard algebra checks. Run with Python 3.10 or newer.

These checks test finite identities and normalizations. They do not estimate
asymptotic exponents. All coefficients are Gaussian dyadic rationals, stored
as Python integers with a common power-of-two denominator per polynomial.
"""

from fractions import Fraction
from functools import lru_cache


@lru_cache(maxsize=200000)
def sign(a, b):
    # Bit 0 represents the central scalar i. Bits 1, 2, ... represent
    # ordered Clifford generators g_0, g_1, ... . The odd-indexed g's
    # square to -1, the others to +1. Count inversions and repeated factors.
    parity = a & b & 1
    a >>= 1
    b >>= 1
    while a:
        bit = a & -a
        parity += (b & (bit - 1)).bit_count()
        if (b & bit) and (bit.bit_length() % 2 == 0):
            parity += 1
        a ^= bit
    return -1 if parity % 2 else 1


class Poly:
    def __init__(self, coeff, exp=0):
        self.coeff = {k: v for k, v in coeff.items() if v}
        self.exp = exp

    def __add__(self, other):
        if isinstance(other, int):
            other = Poly({0: other})
        exp = max(self.exp, other.exp)
        out = {k: v << (exp - self.exp) for k, v in self.coeff.items()}
        for k, v in other.coeff.items():
            out[k] = out.get(k, 0) + (v << (exp - other.exp))
        return Poly(out, exp)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.coeff.items()}, self.exp)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({k: other * v for k, v in self.coeff.items()}, self.exp)
        out = {}
        for a, x in self.coeff.items():
            for b, y in other.coeff.items():
                k = a ^ b
                out[k] = out.get(k, 0) + x * y * sign(a, b)
        return Poly(out, self.exp + other.exp)

    __rmul__ = __mul__

    def __truediv__(self, d):
        if d < 0:
            return -self / (-d)
        if d == 0 or (d & (d - 1)):
            raise ValueError("expected a positive power of two")
        return Poly(self.coeff, self.exp + d.bit_length() - 1)

    def trace(self):
        # Normalized trace. Every nonempty Clifford word is traceless.
        if self.coeff.get(1):
            raise ValueError("trace has an imaginary part")
        return Fraction(self.coeff.get(0, 0), 1 << self.exp)

    def at_most_one_site(self):
        def keep(key):
            word = key >> 1
            while word and not word & 15:
                word >>= 4
            return word < 16
        return Poly({k: v for k, v in self.coeff.items() if keep(k)}, self.exp)


imag = Poly({1: 1})
chi = Fraction(1, 8)
species = range(2)
components = range(3)
checks = 0


def check(label, value, expected=0):
    global checks
    difference = value - expected
    if isinstance(difference, Poly):
        difference = difference.coeff
    if difference:
        raise AssertionError((label, difference))
    checks += 1


def derivative(h, x):
    return imag * (h * x - x * h)


def cross(a, b, r):
    s, t = (r + 1) % 3, (r + 2) % 3
    return a[s] * b[t] - a[t] * b[s]


class Chain:
    def __init__(self, n, ring=False, particle_hole=False):
        self.n = n
        self.sites = range(n)
        self.bonds = range(n if ring else n - 1)
        self.c, self.cd = {}, {}
        for x in self.sites:
            for b in species:
                # g_2j = c_j + c_j^dagger, g_(2j+1) = c_j - c_j^dagger.
                bit = 1 << (1 + 4*x + 2*b)
                c, cd = Poly({bit: 1, 2*bit: 1}, 1), Poly({bit: 1, 2*bit: -1}, 1)
                if particle_hole and b == 1:
                    c, cd = (-1)**x * cd, (-1)**x * c
                self.c[x,b], self.cd[x,b] = c, cd
        self.d = {(x,b): self.cd[x,b]*self.c[x,b] - Poly({0: 1}, 1)
                  for x in self.sites for b in species}
        self.V = sum(self.d[x,0]*self.d[x,1] for x in self.sites)
        self.h = [-sum(self.hop(x, x+1, b) + self.hop(x+1, x, b)
                       for b in species) for x in self.bonds]
        self.H0 = sum(self.h)
        self.S = [self.T(x, x) for x in self.sites]
        self.j = [[-imag*(self.T(x, x+1)[a] - self.T(x+1, x)[a])
                   for a in components] for x in self.bonds]

    def hop(self, x, y, b):
        return self.cd[x % self.n,b] * self.c[y % self.n,b]

    def T(self, x, y):
        p = self.cd[x % self.n,0]*self.c[y % self.n,1]
        m = self.cd[x % self.n,1]*self.c[y % self.n,0]
        return [(p+m)/2, -imag*(p-m)/2, (self.hop(x,y,0)-self.hop(x,y,1))/2]

    def J(self, a):
        return sum(j[a] for j in self.j)

    def C(self, x, y, a):
        return cross(self.S[x], self.S[y], a)

    def A(self, x, a):
        return cross(self.S[x], self.j[x], a) - cross(
            self.j[x], self.S[(x+1) % self.n], a)

    def K(self, x, a):
        return self.T(x,x+2)[a] + self.T(x+2,x)[a] - 2*self.S[(x+1) % self.n][a]

    def Q3(self, u):
        # The unnormalized sum, (1+|U|) times (L14).
        def flux(x, b, r):
            return -imag*(self.hop(x,x+r,b) - self.hop(x+r,x,b))
        return sum(flux(x,b,2) - u*flux(x,b,1)*(
            self.d[x,1-b] + self.d[(x+1) % self.n,1-b])
            for x in self.sites for b in species)


def ring_checks():
    m = Chain(6, ring=True)
    p = Chain(6, ring=True, particle_hole=True)
    for x in m.c:
        for y in m.c:
            check("CAR annihilators", m.c[x]*m.c[y] + m.c[y]*m.c[x])
            check("CAR mixed", m.cd[x]*m.c[y] + m.c[y]*m.cd[x], int(x == y))
    check("partial particle-hole hopping", p.H0, m.H0)
    check("partial particle-hole potential", p.V, -m.V)
    for x in m.sites:
        check("partial particle-hole density", p.S[x][2], (m.d[x,0]+m.d[x,1])/2)
        y = (x + 1) % m.n
        for a in components:
            check("continuity", derivative(m.H0, m.S[x][a]),
                  m.j[x-1][a] - m.j[x][a])
            check("on-site symmetry", derivative(m.V, m.S[x][a]))
            check("U4 free", derivative(m.H0, m.j[x][a]), m.K(x,a)-m.K(x-1,a))
            check("U4 local interaction", derivative(m.V, m.j[x][a]), -m.A(x,a))
            check("L10", derivative(m.h[x], m.C(x,y,a)), m.A(x,a))
    for a in components:
        j = m.J(a)
        check("spin variance", (m.S[0][a]*m.S[0][a]).trace(), chi)
        check("free uniform current", derivative(m.H0, j))
        check("current norm", (j*j).trace()/m.n, Fraction(1,4))
        check("area variance", (m.C(0,1,a)*m.C(0,1,a)).trace(), Fraction(1,32))
        check("area orthogonality", (m.C(0,1,a)*j).trace())
    total_spin = sum(s[2] for s in m.S)
    for u in (-3, 0, 2):
        q = m.Q3(u)
        check("scalar conservation L14", derivative(m.H0+u*m.V,q))
        check("scalar overlap L15", (m.J(2)*q*total_spin).trace()/m.n,
              Fraction(u,8))
    print("6-site periodic CAR, particle-hole, U4, L10-L11 and L14-L15 passed")
    print("chi = 1/8, current norm squared per site = 1/4, pair variance = 1/32")
    print("unnormalized Q3 times total spin overlap per site = U/8 at U = -3, 0, 2")


def open_checks():
    m = Chain(5)
    for f in ((0,1,1,1,1), (0,1,2,5,-2)):
        for a in components:
            y = sum(f[j-i]*m.C(i,j,a) for i in m.sites for j in m.sites if i<j)
            b = sum((f[distance]-f[distance+1])*cross(m.j[x],m.S[n],a)
                    for x in m.bonds for n in m.sites if n != x and n != x+1
                    for distance in [n-x-1 if n>x else x-n])
            edge = 2*(m.S[0][a]-m.S[-1][a])
            for u in (-2, 1):
                check("open Yangian including edges",
                      derivative(m.H0+u*m.V, m.J(a)+u*y), edge+u*b)
    print("5-site open Yangian with endpoint term and two cutoffs passed")
    left, right = 1, 3
    for a in components:
        area = sum(m.C(i,j,a) for i in range(left,right)
                   for j in range(i+1,right+1))
        current = sum(m.j[i][a] for i in range(left,right))
        boundary = sum(cross(m.j[left-1],m.S[i],a) for i in range(left+1,right+1))
        boundary -= sum(cross(m.S[i],m.j[right],a) for i in range(left,right))
        for u in (-2, 1):
            check("W2 interior window",
                  derivative(m.H0+u*m.V,current+u*area),
                  m.K(right-1,a)-m.K(left-1,a)+u*boundary)
    print("3-site interior window W2 with exterior bonds passed")
    return m


def cubic_checks(m):
    # Any symmetric weight vanishing at open ends tests the algebra.
    # This nonconstant choice includes every coincidence pattern in the bulk.
    def G(x, y, z):
        if min(x,y,z) == 0 or max(x,y,z) == m.n-1:
            return 0
        return 5 + x+y+z - 2*(x*y+y*z+z*x) + 3*x*y*z

    def F(x, z):
        return G(x,x+1,z)

    def B(x):
        return sum(((y>x)-(y<x))*G(x,y,y) for y in m.sites)

    def delta(x,y,z):
        return G(x+1,y,z)-G(x,y,z)

    sites, bonds, S, j = m.sites, m.bonds, m.S, m.j
    pairs = [(i,h) for i in sites for h in sites if i<h]
    area = sum(G(i,h,k)*m.C(i,h,2)*S[k][1] for i,h in pairs for k in sites)
    subtraction = sum(B(x)*S[x][0] for x in sites)/8
    current = sum(F(i,k)*j[i][2]*S[k][1] for i in bonds for k in sites)
    check("U9 one-site projection", area.at_most_one_site(), subtraction)
    check("U9 current projection", current.at_most_one_site())
    same = sum(F(x,k)*m.A(x,2)*S[k][1] for x in bonds for k in sites)
    separated = sum(((y>x)-(y<x))*delta(x,y,k)*cross(j[x],S[y],2)*S[k][1]
                    for x in bonds for y in sites if y != x and y != x+1
                    for k in sites)
    spectator = sum(delta(x,i,h)*m.C(i,h,2)*j[x][1]
                    for x in bonds for i,h in pairs)
    check("U11", derivative(m.H0, area), same+separated+spectator)
    check("U11 interaction cancellation", derivative(m.V, current), -same)
    remainder = sum((F(x,k)-F(x+1,k))*m.K(x,2)*S[k][1]
                    for x in range(m.n-2) for k in sites)
    remainder += sum((F(x,k+1)-F(x,k))*j[x][2]*j[k][1]
                     for x in bonds for k in bonds)
    check("U12", derivative(m.H0,current), remainder)
    main = 0
    for x in bonds:
        scalar = sum(((y>x)-(y<x))*delta(x,y,y)
                     for y in sites if y != x and y != x+1)
        check("U13 coefficient", scalar-(B(x+1)-B(x)), G(x+1,x,x)+G(x,x+1,x+1))
        main += (G(x+1,x,x)+G(x,x+1,x+1))*j[x][0]/2
    # Direct contraction at k=y. Remove it from the separated derivative,
    # then add back the desired current with the full U9 normalization.
    contraction = sum(((y>x)-(y<x))*delta(x,y,y)*j[x][0]
                      for x in bonds for y in sites if y != x and y != x+1)/8
    for u in (-2, 1):
        primitive = 4*(area-subtraction+current/u)
        check("U9-U13 full derivative", derivative(m.H0+u*m.V, primitive),
              main+4*(separated-contraction+spectator+remainder/u))
    print("5-site open cubic derivative U9-U13 with coincidences passed")


if __name__ == "__main__":
    ring_checks()
    cubic_checks(open_checks())
    print("Exact checks passed =", checks)
