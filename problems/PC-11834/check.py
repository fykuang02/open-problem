"""Direct checks for PC-11834. No external dependencies."""
from fractions import Fraction as Q
from itertools import permutations, product
from cmath import exp


def fourth():
    # Orthogonal reflection conjugating the balanced diagonal involution.
    n = 6
    rr = range(n)
    v = [1, 2, 3, -4, -5, 7]
    norm = sum(x*x for x in v)
    h = [[(i == j)-Q(2*v[i]*v[j], norm) for j in rr] for i in rr]
    a = [[sum(h[i][k]*h[k][j]*(1 if k < n//2 else -1)
              for k in rr) for j in rr] for i in rr]
    assert all(sum(a[i][k]*a[k][j] for k in rr) == (i == j) for i,j in product(rr,repeat=2))
    s = sum(a[i][i]**2 for i in rr)/n
    p = sum(x**4 for row in a for x in row)/n
    q = sum(a[i][i]**4 for i in rr)/n
    c = sum(a[i][i]*a[j][j]*a[i][j]**2 for i,j in product(rr,repeat=2))/n
    def cycle(b, indices):
        return sum(b[i][j]*a[j][k]*b[k][l]*a[l][i] for i,j,k,l in indices)/n
    restricted = cycle(a, permutations(rr,4))
    defect = 1-restricted-2*(1-s)**2
    assert defect == -p-2*c+6*q-2*s*s
    assert p <= abs(defect)+4*s
    for z in (.8, -.17, .11j, -.11j, .2+.1j):
        b = [[exp(1j*z*(i-j))*float(a[i][j]) for j in rr] for i in rr]
        def uv(i,j):
            return b[i][j]*float(a[j][i]) if i != j else 0
        unrestricted = cycle(b, ((i,j,k,l) for i,j,k,l in product(rr,repeat=4)
                                  if i != j and j != k and k != l and l != i))
        first = sum(sum(uv(i,j) for j in rr)**2 for i in rr)/n
        second = sum(sum(uv(j,i) for j in rr)**2 for i in rr)/n
        correction = sum(uv(i,j)**2 for i,j in product(rr,repeat=2))/n
        direct = cycle(b, permutations(rr,4))
        assert abs(direct-unrestricted+first+second-correction) < 1e-11
    print("Fourth-order identity at zero (exact) and 5 complex or real lags passed")


def xxz():
    L = 8
    site = 1
    states = [i for i in range(1 << L) if i.bit_count() == L//2]
    def z(i, j):
        return 1-2*((i >> j) & 1)
    def act(i, mode):
        if mode == "H":
            yield i, Q(z(i,0),1000)+Q(11,20)*sum(z(i,j)*z(i,j+1) for j in range(L-1))
            bonds = range(L-1)
        else:
            bonds = (site-1,site)
        for j in bonds:
            if z(i,j) != z(i,j+1):
                yield i^(3 << j), 2
    for i in states:
        lhs, rhs, expansion = {}, {}, {}
        for j, u in act(i,"H"):
            for k, v in act(j,"H"):
                diff = z(i,site)-2*z(j,site)+z(k,site)
                lhs[k] = lhs.get(k,0)+u*v*diff*(1+z(k,site)*z(i,site))
        for j, u in act(i,"V"):
            for k, v in act(j,"V"):
                rhs[k] = rhs.get(k,0)+8*u*v*z(i,site)
        expansion[i] = 4*z(i,site)-2*(z(i,site-1)+z(i,site+1))
        if z(i,site-1) != z(i,site+1):
            expansion[i^(5 << (site-1))] = 4*z(i,site)
        for k in states:
            assert lhs.get(k,0) == rhs.get(k,0) == 8*expansion.get(k,0)
    print("XXZ L=8, zero magnetization, j=2, exact matrix entries checked:",len(states)**2)


def separator():
    def conference(i,j):
        if i == j:
            return 0
        if 0 in (i,j):
            return 1
        return 1 if (i-j)%5 in (1,4) else -1
    c = conference
    rr = range(6)
    for i,j in product(rr,repeat=2):
        assert sum(c(i,k)*c(k,j) for k in rr) == 5*(i == j)
    # Fourier coefficients of 5 sqrt(5) times b_a(t).
    def b(a,k):
        return sum(c(a,i)*c(i,j)*c(j,a) for i,j in product(rr,repeat=2) if i-j == k)
    assert [b(0,k) for k in range(6)] == [0,4,-3,-2,1,0]
    for k in range(-5,6):
        assert sum(b(i,k) for i in rr) == 0
    gpi = sum((1 if i==0 else -1)*(1 if k%2==0 else -1)*b(i,k)
              for k in range(-5,6) for i in rr)
    limit = Q(3*gpi**2, 8**2 * 5**3)
    assert limit == Q(12,125)
    print("Conference signs, orthogonality and Fourier modes passed")
    print("Separating family, limiting sixth-order defect at pi =", limit)
    for n in (2,4,8,16):
        h = [[(-1)**((i&j).bit_count()) for i in range(n)] for j in range(n)]
        assert all(sum(x*y for x,y in zip(h[i],h[j])) == n*(i==j)
                   for i,j in product(range(n),repeat=2))
    print("Walsh orthogonality passed at n=2,4,8,16")


if __name__ == "__main__":
    fourth()
    xxz()
    separator()
