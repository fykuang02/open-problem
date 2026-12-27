"""Exact checks for the flat-link addendum. Python 3.10+, standard library."""
from itertools import product


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


# Gaussian integers and row-major 2 by 2 matrices of Gaussian integers.
O, R, J = (0, 0), (1, 0), (0, 1)
I = (R, O, O, R)


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def mul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def conj(a):
    return (a[0], -a[1])


def scale(n, a):
    return tuple(mul((n, 0), z) for z in a)


def adj(a):
    return tuple(conj(a[i]) for i in (0, 2, 1, 3))


def mm(a, b):
    return tuple(add(mul(a[i], b[j]), mul(a[i+1], b[j+2]))
                 for i, j in product((0, 2), range(2)))


def ordered(*matrices):
    a = I
    for b in matrices:
        a = mm(a, b)
    return a


# Bits x-up, x-down, y-up, y-down. The particle-hole map sends vacuum
# to the full state and each creator to the signed annihilator.
def sign(mask, i):
    return (-1)**((mask & ((1 << i) - 1)).bit_count())


def ph(mask):
    full, s = 15, 1
    for i in reversed(range(4)):
        if mask & (1 << i):
            s *= sign(full, i) * (1 if i < 2 else -1)
            full ^= 1 << i
    return full, s


def hop(mask, a, reverse=False):
    out = [O]*16
    x, y = (2, 0) if reverse else (0, 2)
    for i, j in product(range(2), repeat=2):
        u, v = x+i, y+j
        if mask & (1 << v) and not mask & (1 << u):
            tmp = mask ^ (1 << v)
            out[tmp ^ (1 << u)] = mul((sign(mask, v)*sign(tmp, u), 0), a[2*i+j])
    return out


def check_ph():
    # A real basis of all complex hopping matrices. Check the oriented
    # hopping identity on every Fock basis column before adding its adjoint.
    for k, z, m in product(range(4), (R, J), range(16)):
        a = tuple(z if i == k else O for i in range(4))
        left = [O]*16
        for target, value in enumerate(hop(m, a)):
            j, s = ph(target)
            left[j] = mul((s, 0), conj(value))
        j, s = ph(m)
        require(tuple(left) == scale(s, hop(j, adj(a), True)), "particle-hole")
    print("PASS particle-hole: 8 real basis matrices x 16 Fock columns")


L = 8  # Diagnostic geometry only.
X, Y = (O, J, J, O), (O, R, R, O)
EX, EY = (1, 0), (0, 1)


def frame(p):
    # Numerator with denominator 5. Lift to [0,2L)^2.
    i, j = p
    rotation = ((3, 0), (4, 0), (-4, 0), (3, 0))
    g = rotation if i % 2 else scale(5, I)
    if j % 2:
        g = mm(g, (R, O, O, J))
    return ordered(X if i >= L else I, Y if j >= L else I, g)


def link(p, d):
    # Periodic positive-direction links with denominator 25.
    u = (p[0] % L, p[1] % L)
    return mm(adj(frame(u)), frame(add(u, d)))


def check_geometry():
    sites = list(product(range(L), repeat=2))
    links = {link(p, d) for p in sites for d in (EX, EY)}
    require(any(mm(a, b) != mm(b, a) for a, b in product(links, repeat=2)),
            "example should include noncommuting links")
    for a in links:
        require(mm(a, adj(a)) == scale(25**2, I), "unitary")
    for p in sites:
        square = ordered(link(p, EX), link(add(p, EX), EY),
                         adj(link(add(p, EY), EX)), adj(link(p, EY)))
        require(square == scale(25**4, I), "plaquette")
    for d, target in ((EX, X), (EY, Y)):
        cycle = ordered(*(link((k*d[0], k*d[1]), d) for k in range(L)))
        require(cycle == scale(25**L, target) != scale(25**L, I), "holonomy")
    require(mm(X, Y) == mm(Y, X), "commuting cycles")
    print("PASS 64 plaquettes, noncommuting links, two nontrivial commuting cycles")

    for p, (w, h) in product(sites, ((3, 3), (5, 5), (6, 5), (5, 6))):
        for i, j in product(range(w), range(h)):
            u = add(p, (i, j))
            f = frame(u)
            require(mm(f, adj(f)) == scale(25, I), "local frame")
            for d in (EX, EY):
                if i+d[0] < w and j+d[1] < h:
                    require(mm(f, link(u, d)) == scale(25, frame(add(u, d))),
                            "patch transport")
    print("PASS 256 translated rectangles, including seam crossings")


def check_threshold():
    # Units 1/1000 for energy and 1/10^9 for the edge coefficient.
    a, b = 78549266, 10**9
    require(48*a*a + 149*a*b > 12*b*b, "edge coefficient")
    require(155-151 == 12000-11996, "dimer slack")
    print("PASS insertion constants at 11.996")


if __name__ == "__main__":
    check_ph()
    check_geometry()
    check_threshold()
