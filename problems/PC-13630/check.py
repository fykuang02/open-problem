"""Independent enumeration and transfer matrix checks for Model I."""
from itertools import product
import numpy as np


def transfer(w, x, g):
    allcols = (1 << w)-1
    states = [(p, b) for p, b in product(range(1 << w), repeat=2) if not p & b]
    ix = {s: i for i, s in enumerate(states)}
    T = np.zeros((len(ix), len(ix)))

    def tile(bits, rods):
        if not bits:
            yield rods
            return
        i = bits & -bits
        yield from tile(bits ^ i, rods)
        if bits & (2*i):
            yield from tile(bits ^ (3*i), rods | i)

    for (p, b), i in ix.items():
        for out in range(1 << w):
            if out & b:
                continue
            d = allcols ^ b ^ out
            for rods in tile(d, 0):
                mon = d.bit_count()-2*rods.bit_count()
                runs = (rods & ~(rods << 2)).bit_count()
                T[i, ix[d, out]] += x**((d & ~p).bit_count()+runs+g*mon)
    return T


def direct(w, l, x, g):
    # Each bond is named by its initial site and positive direction.
    vertices = set(product(range(w), range(l)))
    steps = [(1, 0), (0, 1)]

    def visit(left, rods):
        if not left:
            contacts = sum((i+2*dx, (j+2*dy) % l, dx, dy) in rods
                           for i, j, dx, dy in rods)
            return x**(g*(w*l-2*len(rods))+len(rods)-contacts)
        i, j = min(left)
        left = left-{(i, j)}
        total = visit(left, rods)
        for dx, dy in steps:
            for s in (-1, 1):
                other = (i+s*dx, (j+s*dy) % l)
                if other in left:
                    start = (i, j) if s == 1 else other
                    total += visit(left-{other}, rods | {(*start, dx, dy)})
        return total
    return visit(vertices, set())


def effective(w, g):
    A = np.zeros((1 << w,)*2)
    for b in range(1 << w):
        for j in range(w-1):
            if (b >> j) & 3 in (0, 3):
                A[b, b ^ (3 << j)] += 1
        if g == 2:
            for j in range(w):
                A[b, b ^ (1 << j)] += 1
    return np.linalg.eigvalsh(A)[-1]


for g in (2, 3):
    x = .31
    Z = direct(3, 6, x, g)
    assert abs(np.trace(np.linalg.matrix_power(transfer(3, x, g), 6))-Z) < 1e-10
    u = x**g
    y = min(z.real for z in np.roots([u*(1-x), -1, -u, 1])
            if abs(z.imag) < 1e-10 and z.real > 0)
    F = [1.]
    for n in range(1, 300):
        F.append((x*y**n if n % 2 == 0 else 0.) +
                 sum(u*(x if k else 1)*y**(2*k+1)*F[n-2*k-1]
                     for k in range((n+1)//2)))
    assert max(F[1:]) < 2*x
    a = effective(4, g)
    if g == 3:
        assert abs(a-sum(2*np.cos(k*np.pi/5) for k in (1, 2))) < 1e-12
    vals = []
    for z in (.06, .025, .01):
        R = max(abs(np.linalg.eigvals(transfer(4, z, g))))
        vals.append(2*np.log(R)/z**3)
    assert abs(vals[-1]-a) < abs(vals[0]-a)/3 and abs(vals[-1]-a) < .15
    print("gamma", g, "direct Z", f"{Z:.7f}", "max scaled segment", f"{max(F[1:]):.7f}")
    print("two-row slopes", *(f"{v:.5f}" for v in vals), "limit", f"{a:.5f}")
