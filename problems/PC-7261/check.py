"""Radial quadrature and scale checks, no search over densities."""
import mpmath as mp

mp.mp.dps = 32
def costs(d, delta):
    m = d-1
    area = 2*mp.pi**(mp.mpf(m)/2)/mp.gamma(mp.mpf(m)/2)
    expected = mp.pi**(mp.mpf(d)/2)/mp.gamma(1+mp.mpf(d)/2)/2
    cuts = [0, mp.sqrt(1-delta), 1]
    def integral(f):
        return area*mp.quad(lambda r:r**(m-1)*f(r), cuts)
    def profile(r):
        t = 1-r*r
        return t**mp.mpf(".25") if t >= delta else t*delta**mp.mpf("-.75")
    def slope(r):
        t = 1-r*r
        if t >= delta:
            return -r/2*t**mp.mpf("-.75")
        return -2*r*delta**mp.mpf("-.75")
    scale = mp.sqrt(expected/integral(lambda r:profile(r)**2))
    def n(r):
        return (scale*profile(r))**2
    assert abs(integral(n)-expected) < mp.mpf("1.e-22")
    raw = integral(lambda r:r*r*n(r)+n(r)**3/3)
    diff = raw - d*expected/(d+2)
    def exact_excess(r):
        u = mp.sqrt(1-r*r)
        return (n(r)-u)**2*(n(r)+2*u)/3
    assert abs(integral(exact_excess)-diff) < mp.mpf("1e-22")
    kinetic = scale**2*integral(lambda r:(m*profile(r)/2+r*slope(r))**2)
    return diff/delta**mp.mpf("2.5"), kinetic*mp.sqrt(delta)

for d in (2, 3):
    for k in (4, 8, 12):
        a, b = costs(d, mp.mpf(2)**(-k))
        assert .01 < a < 5 and .1 < b < 20
        print(f"d={d} delta=2^-{k:2d}  scaled J gap={float(a):.7f}  scaled D={float(b):.7f}")
# Lower bound from ||v-mean(v)|| <= ||v-b|| + ||b'||/pi for v=z^(1/4).
var = 2*(mp.sqrt(8)-1)/3 - (4*(mp.power(2, mp.mpf("1.25"))-1)/5)**2
c = var/(1+mp.pi**(-2))
assert c > mp.mpf(".002")
print("Poincare lower bound on the two squared norms:", mp.nstr(c, 9))
for L in (64, 512, 4096):
    delta = mp.power(L, -mp.mpf(2)/3)
    assert mp.almosteq(L*delta**mp.mpf("2.5"), 1/(L*mp.sqrt(delta)))
    assert (mp.mpf(7)/4)**2+2*delta < 4
    print("L", L, " common prefactor", mp.nstr(1/(L*mp.sqrt(delta)), 9))
