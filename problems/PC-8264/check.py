"""Finite exact checks for PC-8264. Run: python -B -I check.py

All weights and matrix elements are integers or fractions. No time fitting.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, prod


@lru_cache(None)
def multiplets(real, width):
    """Multiplicity of each twice-spin in a tree with right-side padding."""
    if real == 0:
        return {0: 1}
    if width == 1:
        return {1: 1}
    half = width // 2
    left = multiplets(min(real, half), half)
    right = multiplets(max(0, real - half), half)
    out = Counter()
    for (a, na), (b, nb) in product(left.items(), right.items()):
        for s in range(abs(a - b), a + b + 1, 2):
            deficit = (a + b - s) // 2
            assert 0 <= 2 * deficit <= real - s
            out[s] += na * nb
    return out


def forest_checks():
    cases = 0
    for n in range(1, 65):
        for root in (1, 2, 4, 8, 16, 32, 64):
            start, counts = 0, Counter({0: 1})
            while start < n:
                width = max(root, start)
                real = min(n - start, width)
                merged = Counter()
                for spin, mult in multiplets(real, width).items():
                    for magnetic in range(-spin, spin + 1, 2):
                        particles = (real + magnetic) // 2
                        for k, v in counts.items():
                            merged[k + particles] += v * mult
                counts = merged
                start += width
            assert counts == {k: comb(n, k) for k in range(n + 1)}
            cases += 1
    print(f"Tree and forest labels: {cases} cases, all magnetization sectors OK")


def sorted_flow(steps=24):
    # Integer masses with common denominator, updated *before* sorting.
    mass, denominator = Counter({(0, 0, 0): 1}), 1
    cost = Fraction(0)
    for r in range(steps + 1):
        count = comb(r + 2, 2)
        assert len(mass) == count and all(w * count == denominator for w in mass.values())
        vertices, edges, new = Counter(), Counter(), Counter()
        for x, w in mass.items():
            src = tuple(sorted(x, reverse=True))
            vertices[src] += w
            if r == steps:
                continue
            for i in range(3):
                y = x[:i] + (x[i] + 1,) + x[i+1:]
                dst = tuple(sorted(y, reverse=True))
                assert all(a <= b for a, b in zip(src, dst)) and sum(dst) == r + 1
                new[y] += w * y[i]
                edges[src, dst] += w * y[i]
        maximum = Fraction(max(vertices.values()), denominator)
        assert maximum <= Fraction(6, count)
        if r < steps:
            mass, denominator = new, denominator * (r + 3)
            assert sum(edges.values()) == denominator
            energy = Fraction(sum(w*w for w in edges.values()), denominator**2)
            assert energy <= maximum
            cost += energy
    assert cost <= 12
    print(f"Uniform triples and sorted unit flow: levels 0..{steps} OK, squared flow sum <= 12")


def distribution(weights):
    # Each bit has probability q/4. The denominator 4^n cancels in projection.
    counts = [0] * (len(weights) + 1)
    for bits in product((0, 1), repeat=len(weights)):
        counts[sum(bits)] += prod(q if b else 4-q for b, q in zip(bits, weights))
    return counts


def projection_checks():
    valid = zero = 0
    for n in range(1, 6):
        laws = [distribution(w) for w in combinations_with_replacement(range(5), n)]
        for a, b in product(laws, repeat=2):
            w = [u*v for u, v in zip(a, b)]
            z = sum(w)
            if z == 0:
                zero += 1
                continue
            first = sum(i*x for i, x in enumerate(w))
            second = sum(i*i*x for i, x in enumerate(w))
            assert 0 <= z*second - first**2 <= z*first
            for i in range(n-1):
                assert (i+1)*w[i+1]**2 >= (i+2)*w[i]*w[i+2]
            valid += 1
    print(f"Projected count variance and ratio inequalities: {valid} cases OK, {zero} zero events excluded")


def projected_vector_checks():
    # Unnormalized spinors (down, up). Work directly in the projected basis.
    cases = bonds = 0
    for n in range(1, 6):
        for offset in range(3):
            spins = [(1 + (i+offset) % 3, (-1)**i * (1 + (2*i+offset) % 5))
                     for i in range(2*n)]

            def mass(sites, count):
                return sum(prod(site[x]**2 for site, x in zip(sites, bits))
                           for bits in product((0, 1), repeat=len(sites)) if sum(bits) == count)

            rows = {}
            for bits in product((0, 1), repeat=2*n):
                if sum(bits) == n:
                    rows.setdefault(bits[:n], {})[bits[n:]] = prod(
                        site[x] for site, x in zip(spins, bits))
            reduced = Counter()
            for amplitudes in rows.values():
                for (u, a), (v, b) in product(amplitudes.items(), repeat=2):
                    assert sum(u) == sum(v)
                    reduced[u, v] += a*b
            for k in range(n+1):
                weight = mass(spins[:n], n-k)*mass(spins[n:], k)
                # In each positive block, purity equal to trace squared gives rank one.
                block = [(u, v, a) for (u, v), a in reduced.items() if sum(u) == k]
                assert sum(a for u, v, a in block if u == v) == weight
                assert sum(a*a for _, _, a in block) == weight**2
            psi = {left + right: a for left, row in rows.items() for right, a in row.items()}
            for j in range(2*n-1):
                (a, b), (c, d) = spins[j:j+2]
                expected = (a*d - b*c)**2 * mass(spins[:j]+spins[j+2:], n-1)
                direct = sum(v*(v - psi[x[:j]+(x[j+1], x[j])+x[j+2:]]) for x, v in psi.items())
                assert direct == expected  # twice the unnormalized bond energy
                bonds += 1
            cases += 1
    print(f"Projected vectors: {cases} Schmidt decompositions and {bonds} singlet weights OK")


def laplacian(vector, sites):
    """Apply 2H in the spin basis, one bit per site."""
    out = Counter()
    for x, weight in vector.items():
        for i in range(sites - 1):
            if ((x >> i) & 3) in (1, 2):
                out[x] += weight
                out[x ^ (3 << i)] -= weight
    return out


def jacobian_checks(order=6):
    half = 3*order + 3
    wall = (1 << half) - 1
    vectors = [Counter({wall: 1})]
    for _ in range(2*order):
        vectors.append(laplacian(vectors[-1], 2*half))
    moments = [Fraction(v[wall], 2**i) for i, v in enumerate(vectors)]
    assert moments[1] == Fraction(1, 2)
    jac = []
    for i in range(1, order + 1):
        row = []
        for j in range(1, order + 1):
            inner = sum(a * vectors[j][x] for x, a in vectors[i].items())
            assert Fraction(inner, 2**(i+j)) == moments[i+j]
            row.append(2 * (moments[i+j] - moments[i]*moments[j]))
        jac.append(row)
    # Positive pivots verify positive definiteness of all leading submatrices.
    det = Fraction(1)
    print(f"Central moment Jacobian on {2*half} sites, order and leading determinant")
    for i in range(order):
        pivot = jac[i][i]
        assert pivot > 0
        det *= pivot
        print(i+1, det)
        for j in range(i+1, order):
            factor = jac[j][i] / pivot
            for k in range(i+1, order):
                jac[j][k] -= factor * jac[i][k]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    forest_checks()
    sorted_flow()
    projection_checks()
    projected_vector_checks()
    jacobian_checks()
    print("All finite checks passed.")
