"""Check the two conditional identities and the pressure trial on the 4x4 torus."""
from itertools import product
from math import exp, log, e


def branches(c):
    def b(x):
        return exp(-c*x)
    lo, hi = 0., 1.
    for _ in range(100):
        m = (lo+hi)/2
        if b(m) >= m:
            lo = m
        else:
            hi = m
    sym = (lo+hi)/2
    a = 0.
    for _ in range(10000):
        n = b(b(a))
        if abs(n-a) < 1e-14:
            break
        a = n
    return sym, a, b(a)


def enumerate_torus(c):
    L = 4
    vertices = list(product(range(L), repeat=2))
    even = [v for v in vertices if sum(v) % 2 == 0]
    odd = [v for v in vertices if sum(v) % 2]
    def adjacent(x, y):
        return sum(min((i-j) % L, (j-i) % L) for i, j in zip(x, y)) == 1
    nb = {x: {y for y in vertices if adjacent(x, y)} for x in vertices}
    lam = c/4
    p = lam/(1+lam)
    Z = leave = prop = resid = 0.
    first = even[0]
    for bits in product((0, 1), repeat=len(even)):
        E = set(x for b, x in zip(bits, even) if b)
        allowed = {y for y in odd if not E & nb[y]}
        D = len({y for y in nb[first] if not (E-{first}) & nb[y]})
        prob = lam/((1+lam)**D+lam)
        for mask in product((0, 1), repeat=len(allowed)):
            O = {v for bit, v in zip(mask, sorted(allowed)) if bit}
            mass = lam**(len(E)+len(O))
            Z += mass
            leave += mass*(D+1)*int(first in E)
            prop += mass*(D+1)*prob
            resid += mass*(D+1)*(int(not O & nb[first]) -
                                  (1-p)**len(allowed & nb[first]))
    assert abs(leave-prop) < 1.e-10*Z and abs(resid) < 1.e-10*Z
    a = branches(c)[1]
    r = lam*a
    H = -r*log(r)-(1-r)*log(1-r)
    trial = (H+r*log(lam)+(1-r)**4*log(1+lam))/2
    assert trial <= log(Z)/16+1.e-12
    print(f"c={c:.1f} measured pressure={log(Z)/16:.8f} trial={trial:.8f}")


for c in (1., 2., 3., 4., 6.):
    sym, a, b = branches(c)
    phi = a+b+c*a*b
    gain = phi-2*sym-c*sym**2
    assert abs(exp(-c*b)-a) < 2.e-13
    assert (gain > 1.e-7) == (c > e)
    print(f"c={c:.1f} pair=({a:.8f},{b:.8f}) gap over symmetric={gain:.8f}")
    enumerate_torus(c)
print("availability identities and pressure trial passed")
