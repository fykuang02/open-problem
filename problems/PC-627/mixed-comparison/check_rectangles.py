"""Transfer, interpolation and probe-grid regression. Uses the standard library."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def inner(a, b):
    return sum(x*y for x, y in zip(a, b))


def mv(A, v):
    return tuple(inner(x, v) for x in A)


def times(x, y):
    return tuple(a*b for a, b in zip(x, y))


def dec(x):
    return D(x.numerator)/x.denominator


def transfer():
    # Two spins per layer. One longitudinal edge at each spin.
    # exp(2 K_long) = 5/3, exp(K_transverse) = 11/3.
    states = list(product((-1, 1), repeat=2))
    d = [11 if u == v else 3 for u, v in states]
    ids = range(4)
    W = [[d[i]*d[j]*prod(5 if x == y else 3 for x, y in zip(a, b))
          for j, b in enumerate(states)] for i, a in enumerate(states)]
    # Even sector on (a,b,b,a) is [[4114,990],[990,306]].
    eig = (4356, 64, 1936, 144)
    vec = [(990, e-4114, e-4114, 990) for e in eig[:2]]
    vec += [(1, 0, 0, -1), (0, 1, -1, 0)]
    for j, v in enumerate(vec):
        check(mv(W, v) == tuple(eig[j]*x for x in v), "spectrum")
        check(all(inner(v, vec[i]) == 0 for i in range(j)), "orthogonality")
    norm = [inner(v, v) for v in vec]
    T = [[F(x, eig[0]) for x in row] for row in W]
    lam = [F(e, eig[0]) for e in eig]
    u, v = zip(*states)
    energy = times(u, v)
    mean = F(inner(times(energy, vec[0]), vec[0]), norm[0])
    centered = tuple(x-mean for x in energy)

    def exact(marks):
        # Direct integer-layer propagation of a centered covariance.
        seq = sorted(marks, key=lambda q: q[0])
        state = vec[0]
        old = seq[0][0]
        for layer, mark in seq:
            for _ in range(layer-old):
                state = mv(T, state)
            state = times(mark, state)
            old = layer
        return inner(vec[0], state)/norm[0]

    def spectral(seq):
        (_, left), (_, mid), (_, right) = seq
        for i, j in product(ids, repeat=2):
            c = F(inner(times(vec[0], left), vec[i]) *
                  inner(times(vec[i], mid), vec[j]) *
                  inner(times(vec[j], right), vec[0]), norm[0]*norm[i]*norm[j])
            if c:
                yield c, lam[i], lam[j]

    counts = 0
    with localcontext() as ctx:
        ctx.prec = 105
        # Moving layer near each of the two ends and in the interior.
        for mid in (-36, 18, 72):
            seq = sorted([(0, centered), (36, u), (mid, v)], key=lambda q: q[0])
            terms = list(spectral(seq))
            gaps = [seq[j+1][0]-seq[j][0] for j in (0, 1)]
            signs = [int(seq[j+1][0] == mid)-int(seq[j][0] == mid) for j in (0, 1)]
            for h in range(-3, 4):
                result = exact([(0, centered), (36, u), (mid+h, v)])
                check(result > 0, "positive response")
                check(result == sum(c*a**(gaps[0]+h*signs[0])*b**(gaps[1]+h*signs[1])
                                    for c, a, b in terms), "direct vs spectrum")
                # Approximation is checked separately from the exact equality.
                for degree in (6, 18, 80, 300):
                    if degree == 300:
                        check(dec(result) > 2*D(2)**(-degree), "Taylor tolerance below signal")
                    app = D(0)
                    for c, a, b in terms:
                        value = dec(c*a**gaps[0]*b**gaps[1])
                        slope = signs[0]*dec(a).ln()+signs[1]*dec(b).ln()
                        partial = D(1)
                        for k in range(degree, 0, -1):
                            partial = 1+partial*h*slope/k
                        app += value*partial
                    check(abs(app-dec(result)) <= 2*D(2)**(-degree), "Taylor error")
                    counts += 1
    print("two-spin layers, exact spectral comparisons", counts//4, "Taylor tests", counts)


def partition():
    # Verify interval geometry for a range of varied scales, without
    # enumerating the interior of any long interval.
    count = long = 0
    for e in (12, 36, 128, 256):
        s = 1 << e
        L = int(D(s).ln())+1  # s > 1 is a power of two
        threshold = ((1 << (e//4))+L-1)//L
        for x in (12*(1 << (e//2)), 13*s):
            total = 1  # singleton 0
            for sign in (-1, 1):
                for j in range(2*e+1):
                    a, b = 1 << j, min(s*s+1, 2 << j)
                    endings = sorted({a, b} | {n for n in (threshold, x//2+1, 2*x)
                                               if a < n < b and (sign == 1 or n == threshold)})
                    for l, r in zip(endings, endings[1:]):
                        if sign == 1 and x < 2*l < 4*x:
                            continue
                        size, odd = divmod(r-l, 128)
                        u = l
                        for i in range(min(128, r-l)):
                            w = u+size+int(i < odd)-1
                            check(u <= w < 2*u and not (u < threshold <= w), "piece")
                            total += w-u+1
                            count += 1
                            if w-u > 10**7*L**2:
                                N = w-u
                                long += 1
                                check(min(u-1, abs(x-sign*u), abs(x-sign*w)) >= 2*N,
                                      "gap to fixed layer")
                                mesh = (N+10**7*L**2-1)//(10**7*L**2)
                                check(2*3*4*(200*L)**2*mesh < N, "rounding loss")
                            u = w+1
                        check(u == r, "coverage")
            removed = max(0, min(s*s+1, 2*x)-x//2-1)
            check(total == 2*s*s+1-removed, "allowed count")
    check(long > 0, "long lines tested")
    print("grid pieces", count, "long intervals", long)


if __name__ == "__main__":
    transfer()
    partition()
