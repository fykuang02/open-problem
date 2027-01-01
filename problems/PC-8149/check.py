"""Finite checks of signs, Fourier projection and the normalization response."""
from cmath import exp
from itertools import product
from math import cos, fsum, hypot, pi, sin


def j0(x):
    terms = [1.]
    for r in range(1, 55):
        terms.append(terms[-1] * (-(x/(2*r))**2))
    return fsum(terms)


def periodic(f, n=128):
    return sum(f(2*pi*i/n) for i in range(n))/n


def harmonic(a, b):
    # Uniform independent initial headings. Integrate the four leaves first.
    h, f, D = .13, .84, .38
    def integrand(t, analytic):
        z = exp(1j*(t+a*(sin(t)-cos(t))))
        for ds, dc in [(-a, 0), (0, a), (0, 0), (0, 0)]:
            if analytic:
                z *= j0(hypot(b*cos(t)+ds, -b*sin(t)+dc))
            else:
                z *= periodic(lambda r: exp(1j*(b*sin(r-t)+ds*sin(r)+dc*cos(r))))
        return z
    direct, integer = [periodic(lambda t: integrand(t, flag)) for flag in (False, True)]
    val = exp(-D+1j*h*f)
    assert abs(val*(direct-integer)) < 2e-12
    e = 1e-5
    fd = val*direct*(exp(1j*h*e)-exp(-1j*h*e))/(2*e)
    assert abs(fd-1j*h*val*integer) < 3e-12
    print("a, b, absolute difference, response difference", a, b,
          "%.2g" % abs(val*(direct-integer)), "%.2g" % abs(fd-1j*h*val*integer))


def vortex_ratio():
    # Separate four-site, odd angular grid with no ambiguous differences.
    n, y, D = 11, .43, .39
    c = [.44, 1.3, 3.12, 5.1]
    roots = [exp(2j*pi*r/n) for r in range(n)]
    def evaluate(x):
        def ker(i, s):
            v = 2*pi*s/n-c[i]-(x if i == 0 else 0)
            z = [exp(-D*k*k-1j*k*v) for k in range(-12, 13)]
            return sum(z).real, sum(1j*k*t for k, t in zip(range(-12, 13),z)).real
        tab = [[ker(i, s) for s in range(n)] for i in range(4)]
        den = dden = num = dnum = 0
        for p in product(range(n),repeat=4):
            r = sum((p[(i+1)%4]-p[i]+n//2)%n-n//2 for i in range(4))
            assert r in (-n,0,n)
            w = y**abs(r//n)
            for i in (1,2,3):
                w *= tab[i][p[i]][0]
            s, ds = tab[0][p[0]]
            den += w*s
            dden += w*ds
            num += w*s*roots[p[0]]
            dnum += w*ds*roots[p[0]]
        return num/den, (dnum-dden*num/den)/den, dnum/den
    _, exact, naive = evaluate(0)
    eps = 5e-5
    fd = (evaluate(eps)[0]-evaluate(-eps)[0])/(2*eps)
    print("tilted response error, error omitting denominator derivative",
          "%.3g" % abs(fd-exact), "%.3g" % abs(fd-naive))
    assert abs(fd-exact) < 1e-7 and abs(fd-naive) > 1e-4


if __name__ == "__main__":
    for pars in [(0., .31), (.7, .81), (-2.3, .42), (8.2, .55)]:
        harmonic(*pars)
    vortex_ratio()
    t = lambda i,j: sin(2.3*((i%5)*5+j%5)+3)
    A, B = [], []
    for i,j in product(range(5),repeat=2):
        x = t(i,j)
        A.append(sin(x)-sin(t(i-1,j))-cos(x)+cos(t(i,j-1)))
        B.append(sum(sin(v-x) for v in (t(i-1,j),t(i+1,j),t(i,j-1),t(i,j+1))))
    assert abs(fsum(A))+abs(fsum(B)) < 1e-13
    print("periodic activity and sine diffusion both have zero sum")
    for L in (3,4):
        sites = list(product(range(L),repeat=2))
        def neighbors(i,j):
            return ((i*L+(j+1)%L), ((i+1)%L)*L+j)
        nxt = [neighbors(*site) for site in sites]
        for mask in range(1,2**(L*L)-1):
            marked = [i for i,(x,y1) in enumerate(nxt)
                      if (((mask>>i)^(mask>>x)) | ((mask>>i)^(mask>>y1))) & 1]
            assert any(i != j and i not in nxt[j] and j not in nxt[i]
                       for i in marked for j in marked)
        print("nonadjacent active sites in binary fields", L, 2**(L*L)-2)
