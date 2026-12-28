"""Local geometry and exact cubic normal form on two overlapping slow stars."""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def distance(x, y):
    return max(abs(x), abs(y), abs(x + y))


def triangular(x, y):
    # Coordinates in basis (1,1), (-1,2) on A.
    return (2*x + y) // 3, (y - x) // 3


def fast_tri(p):
    x, y = p
    return (x - y) % 3 == 0


def tri_star(p):
    x, y = p
    return {(x + a, y + b) for a, b in product(range(-1, 2), repeat=2)
            if distance(a, b) == 1 and fast_tri((x + a, y + b))}


def kag_star(p):
    x, y, t = p
    return {(x, y), (x + (t == 1), y + (t == 2))}


for q in (3, 5, 8):
    T = q + 1
    # Distinct copies of a color are separated by at least 2T steps.
    for a, b in product(range(-T, T+1), repeat=2):
        if a == b == 0:
            continue
        assert distance(T*(a-b), T*(a+2*b)) >= 2*T
    for x, y in product(range(-T, T+1), repeat=2):
        if fast_tri((x, y)):
            a, b = triangular(x, y)
            assert (a-b, a+2*b) == (x, y)
        else:
            assert len(tri_star((x, y))) == 3
    # Kagome line graph BFS out to distance 2q.
    offsets = [(0, 0), (1, 0), (0, 1)]
    reached = frontier = {(0, 0, 0)}
    for step in range(2*q):
        nxt = set()
        for x, y, t in frontier:
            u, v = offsets[t]
            for w, (a, b) in enumerate(offsets):
                nxt.update([(x, y, w), (x + u - a, y + v - b, w)])
        frontier = nxt - reached
        reached = reached | frontier
    copies = {(x, y) for x, y, t in reached if t == 0 and x % T == y % T == 0}
    assert copies == {(0, 0)}
    print(f"q={q}: T={T}, {T*T} fast labels, Kagome BFS count={len(reached)}")


def add(*mats):
    out = {}
    for mat in mats:
        for ij, value in mat.items():
            out[ij] = out.get(ij, 0) + value
    return {ij: val for ij, val in out.items() if val}


def scale(mat, value):
    return {ij: val*value for ij, val in mat.items() if val*value}


def mul(a, b):
    rows = {}
    for (i, j), v in b.items():
        rows.setdefault(i, []).append((j, v))
    c = {}
    for (i, j), u in a.items():
        for k, v in rows.get(j, []):
            c[i, k] = c.get((i, k), 0) + u*v
    return {ij: value for ij, value in c.items() if value}


def conjugate(series, gen, r):
    out = series.copy()
    for j, term in enumerate(series):
        for n in range(1, (3-j)//r + 1):
            term = add(mul(gen, term), scale(mul(term, gen), -1))
            h = j + n*r
            out[h] = add(out[h], scale(term, Q(1, factorial(n))))
    return out


def check_stars(label, stars, duplicate=False):
    # Adjacent slow centers are mutually exclusive. Also test a third, synthetic
    # duplicate footprint to produce degenerate blocked sectors.
    if duplicate:
        stars = stars + [stars[0]]
    sites = sorted(set.union(*stars))
    charges = [3**j for j in range(len(sites))]
    states = []
    for s, blocked in enumerate([set()] + stars):
        states.extend((s, x) for x in product(*[(0,) if a in blocked else (1, -1)
                                                for a in sites]))
    energy = [sum(m*u for m, u in zip(charges, x)) for _, x in states]
    # Unnormalized X eigenvectors |0> +/- |1> give rational coordinates.
    h0 = {(i, i): Q(e) for i, e in enumerate(energy) if e}
    v = {}
    for i, (s, x) in enumerate(states):
        for j, (t, y) in enumerate(states):
            if s == 0 and t != 0 and all(b == 0 or a == b for a, b in zip(x, y)):
                v[i, j] = Q(1, 2**len(stars[t-1]))
                v[j, i] = Q(1)
    series = [h0, v, {}, {}]
    generators = []
    for r in range(1, 4):
        sgen = {(i, j): val/(energy[i]-energy[j]) for (i, j), val in series[r].items()
                if energy[i] != energy[j]}
        generators.append((r, sgen))
        series = conjugate(series, sgen, r)
        assert all(states[i][1] == states[j][1] for i, j in series[r])
    for i, (s, x) in enumerate(states):
        if s:
            continue
        expected = Q()
        for star in stars:
            vals = [m*u for site, m, u in zip(sites, charges, x) if site in star]
            expected += Q(1, (2**len(star))*sum(vals))
            if len(star) == 2:
                a, b = vals
                assert Q(1, 4*(a+b)) == Q(a-b, 4*(a*a-b*b))
        assert series[2].get((i, i), 0) == expected
        for r in (1, 3):
            assert all(i not in key for key in series[r])
    degeneracy = len(energy) - len(set(energy))
    assert bool(degeneracy) == duplicate
    # Complementary virtual X signs cancel for a repeated footprint.
    assert all(i == j for i, j in series[2])
    # Invert the polynomial map for one clean coherence, then check each
    # coefficient of [H, C_dressed] - Delta * C_dressed in the original frame.
    p = states.index((0, (1,)*len(sites)))
    n = states.index((0, (-1,) + (1,)*(len(sites)-1)))
    coh = [{(p, n): Q(1)}, {}, {}, {}]
    for r, gen in reversed(generators):
        coh = conjugate(coh, scale(gen, -1), r)
    gap0 = energy[p] - energy[n]
    gap2 = series[2].get((p, p), 0) - series[2].get((n, n), 0)
    for r, c in enumerate(coh):
        err = add(mul(h0, c), scale(mul(c, h0), -1), scale(c, -gap0))
        if r >= 1:
            err = add(err, mul(v, coh[r-1]), scale(mul(coh[r-1], v), -1))
        if r >= 2:
            err = add(err, scale(coh[r-2], -gap2))
        assert not err
    if len(stars[0]) == 3:
        a, b, c = [m for site, m in zip(sites, charges) if site in stars[0]]
        val = sum(Q(x*y*z, 64*(a*x+b*y+c*z)) for x, y, z in product((1, -1), repeat=3))
        assert val == Q(a*b*c, 4*((a+b)**2-c*c)*((a-b)**2-c*c))
        assert val
    print(f"{label}: dim={len(states)}, synthetic duplicate={duplicate}, "
          f"dim minus distinct energies={degeneracy}, dressed cubic residual=0")


for dup in (False, True):
    check_stars("triangular", [tri_star((1, 0)), tri_star((0, 1))], dup)
    check_stars("kagome", [kag_star((0, 0, 1)), kag_star((0, 0, 2))], dup)
print("PASS")
