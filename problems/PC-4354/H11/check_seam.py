"""Direct two-box CAR checks of the three weighted seam moments (W2).

This finite diagnostic uses sorted occupation tuples, with the two spins of
each site adjacent. It constructs both transfer operators on the full pair
of boxes and compares their moments with independent one-box expectations.
It does not prove the identities for arbitrary states.
"""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


SIDE = (0, 1)
BONDS = ((0, 1), (2, 3), (0, 2), (1, 3))
WEIGHTS = (Q(3, 2), Q(1))
MU = Q(1041466727786596844, 576460752303423488)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def dot(a, b):
    return sum(x * b.get(key, 0) for key, x in a.items())


def move(out, state, dest, src, factor):
    """Accumulate factor * c_dest^dagger c_src with exterior-product signs."""
    for basis, x in state.items():
        if src not in basis:
            continue
        j = basis.index(src)
        rest = basis[:j] + basis[j+1:]
        if dest in rest:
            continue
        i = bisect_left(rest, dest)
        final = rest[:i] + (dest,) + rest[i:]
        out[final] += (-1)**(i+j) * factor * x


def bond(out, state, a, b, weight):
    for spin in (0, 1):
        move(out, state, 2*a+spin, 2*b+spin, -weight)
        move(out, state, 2*b+spin, 2*a+spin, -weight)


def h0(state, boxes, U, mu):
    """Hopping inside boxes plus U times double occupation minus mu N."""
    out = defaultdict(int)
    for k in range(boxes):
        for i, j in BONDS:
            bond(out, state, i+4*k, j+4*k, 1)
    for basis, x in state.items():
        pairs = sum(j % 2 == 0 and j+1 in basis for j in basis)
        out[basis] += (U*pairs-mu*len(basis))*x
    return {key: x for key, x in out.items() if x}


def transfer(state, weights):
    out = defaultdict(int)
    for i in SIDE:
        bond(out, state, i, i+4, weights[i])
    return {key: x for key, x in out.items() if x}


def tensor(a, b):
    return {i + tuple(j+8 for j in k): x*y
            for i, x in a.items() for k, y in b.items()}


def one_box(U, mixture):
    # Each list entry contains a probability and a non-normalized real state.
    def element(i, j, spin=0):
        result = Q(0)
        for prob, v in mixture:
            out = defaultdict(int)
            move(out, v, 2*i+spin, 2*j+spin, 1)
            result += prob * dot(v, out) / dot(v, v)
        return result

    def double(i):
        return sum(prob * sum(x*x for b, x in v.items()
                              if 2*i in b and 2*i+1 in b) / dot(v, v)
                   for prob, v in mixture)

    require(all(element(i, j) == element(i, j, 1)
                for i, j in product(range(4), repeat=2)), "spin symmetry")
    P = [[element(i, j) for j in SIDE] for i in SIDE]
    require(P[0][1] == P[1][0] != 0, "nonzero tangential term")
    D = [P[i][i] - sum(P[i][j]**2 for j in SIDE) for i in SIDE]
    h = [U*(P[i][i]**2 - double(i)) for i in SIDE]
    # Each side site has one normal neighbour y(i) = i+2.
    v = [element(i, i+2) for i in SIDE]
    r = WEIGHTS
    gradient = (r[0]-r[1])**2
    f = 4 * (sum(r[i]**2*D[i] for i in SIDE) + gradient*P[0][1]**2)
    g = 4 * sum(r[i]*D[i] for i in SIDE)
    d = 4 * (sum(r[i]**2*(h[i]+v[i]) for i in SIDE) + gradient*P[0][1])
    return f, g, d


def check(label, U, E, electrons, mixture):
    require(sum(prob for prob, _ in mixture) == 1, "normalization")
    for prob, state in mixture:
        spins = {tuple(sum(j % 2 == s for j in b) for s in (0, 1)) for b in state}
        require(prob > 0 and dot(state, state) > 0, "positive ensemble")
        require(len(spins) == 1 and sum(next(iter(spins))) == electrons, "counts")
        require(h0(state, 1, U, 0) == {b: E*x for b, x in state.items() if E*x},
                "one-box eigenvalue")

    expected = one_box(U, mixture)
    for mu in (Q(0), MU):
        f = g = d = Q(0)
        for (p, a), (q, b) in product(mixture, repeat=2):
            state = tensor(a, b)
            weight = p*q / dot(state, state)
            physical = transfer(state, (1, 1))
            trial = transfer(state, WEIGHTS)
            norm = dot(trial, trial)
            f += weight * norm
            g += weight * dot(physical, trial)
            d += weight * (dot(trial, h0(trial, 2, U, mu))
                           - 2*(E-mu*electrons)*norm)
        require((f, g, d) == expected, (label, mu, (f, g, d), expected))
    print("PASS W2", label, "U", U, "f", f, "g", g, "d", d, "both fields")


def main():
    # Singlet amplitudes 1,6,8 for coincident, neighbouring and opposite
    # sites. Reorder the up creation followed by the down creation.
    singlet = {}
    for i, j in product(range(4), repeat=2):
        key = tuple(sorted((2*i, 2*j+1)))
        singlet[key] = (-1 if j < i else 1)*(1, 6, 8)[(i ^ j).bit_count()]
    check("pure", 21, -3, 2, [(Q(1), singlet)])

    # On this square, (a,b,-b,-a) has zero hopping energy for any a,b.
    # The spin mixture commutes with each spin count. The second example
    # also mixes spatial orbitals and reverses the sign of the side term.
    def orbital(a, b, spin):
        return {(2*i+spin,): x for i, x in enumerate((a, b, -b, -a))}

    check("spin mixture", 8, 0, 1,
          [(Q(1, 2), orbital(1, 2, s)) for s in (0, 1)])
    check("spin and orbital mixture", 8, 0, 1,
          [(p, orbital(a, b, s)) for s in (0, 1)
           for p, a, b in ((Q(1, 6), 1, 2), (Q(1, 3), 1, -3))])


if __name__ == "__main__":
    main()
