"""Run python check.py with Python 3.10+ and assertions enabled.

Finite algebra test on 4 x 3 variable spins at nearest-neighbor Kc. Add
log(17/16) times the sum of products over four neighbors of each center.
This tests a nonzero perturbation, with no assumption of critical tuning.
Represent a+b*sqrt(2) by (a,b). Every assertion uses integers.
"""
from itertools import product
from math import sqrt

if not __debug__:
    raise RuntimeError("Enable assertions for these checks.")

ZERO, ONE = (0, 0), (1, 0)


def add(x, y, k=1):
    return x[0]+k*y[0], x[1]+k*y[1]


def scale(x, k):
    return k*x[0], k*x[1]


def mul(x, y):
    return x[0]*y[0]+2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


# Bits 0..3 are bonds, bit 4 is an uncentered spin. In W=exp(L) pick
# the log block containing the first label in S. Products are square-free.
MASKS = range(32)
PARTS = [[a for a in range(1, s) if a & (s & -s) and a & s == a] for s in MASKS]


def jet(data, inverse=False):
    """Exponential of a zero-constant jet, or log of a unit-constant jet."""
    out = [ZERO if inverse else ONE] + [ZERO]*31
    for s in range(1, 32):
        t = data[s]
        for a in PARTS[s]:
            if inverse:
                t = add(t, mul(out[a], data[s ^ a]), -1)
            else:
                t = add(t, mul(data[a], out[s ^ a]))
        out[s] = t
    return out


def neighbors(z):
    x, y = z
    return ((x+1, y), (x-1, y), (x, y+1), (x, y-1))


def check(boundary):
    sites = list(product(range(4), range(3)))
    anchors = [(1, 0), (2, 0), (0, 1), (3, 2), (1, 1)]
    ends = [(0, 0), (3, 0), (0, 2), (3, 1)]
    centers = {c for z in sites for c in neighbors(z)}
    exterior = {b for c in centers for b in neighbors(c)} - set(sites)
    if boundary == "free":
        pins = {}
    elif boundary == "switch":  # minus and plus arcs, separated at x=1.5
        pins = {b: -1 if b[0] < 2 else 1 for b in exterior}
    else:
        pins = dict.fromkeys(exterior, 1 if boundary == "plus" else -1)
    available = set(sites) | set(pins)
    edges = [(z, b) for z in sites for b in neighbors(z)
             if b in available and (z < b or b in pins)]
    stars = [neighbors(c) for c in centers if set(neighbors(c)) <= available]
    # Every pair of radius-two protective neighborhoods intersects.
    supports = stars + list(zip(anchors, ends)) + [(anchors[4],)]
    assert all(any(max(abs(x-u), abs(y-v)) <= 4 for x, y in a for u, v in b)
               for a in supports for b in supports)
    # The critical NN weight is proportional to (1+sqrt(2))**agreements.
    nn = [ONE]
    for _ in edges:
        nn.append(mul(nn[-1], (1, 1)))
    # 42*tanh(Kc*k) for k=0..4. Missing free edges are omitted.
    table = [ZERO, (-42, 42), (0, 21), (-6, 30), (0, 28)]
    p, q = 17, 16
    d = (p*q)**len(stars)
    unit, count = 42*d, 2**len(sites)
    scalar, raw = [ZERO]*32, [ZERO]*32
    rows, naive = [], ZERO
    for state in product((-1, 1), repeat=len(sites)):
        spin = pins | dict(zip(sites, state))
        agreements = sum(spin[a] == spin[b] for a, b in edges)
        good = sum(spin[a]*spin[b]*spin[c]*spin[e] == 1 for a, b, c, e in stars)
        bad = len(stars)-good
        # Weight includes d*exp(H), reverse = d*exp(-H).
        weight = scale(nn[agreements], p**(2*good)*q**(2*bad))
        reverse = p**(2*bad)*q**(2*good)
        signs, factors = [1]*32, [ONE]*32
        for i, z in enumerate(anchors):
            t = spin[ends[i]] if i < 4 else 1
            for s in range(1 << i):
                signs[s+(1 << i)] = signs[s]*spin[z]*t
        for s in MASKS:
            raw[s] = add(raw[s], weight, signs[s])
            factors[s] = (signs[s]*unit**s.bit_count(), 0)

        # Radius-one cuts integrate their center only. The four-spin terms
        # use their central anchor and stay unchanged on the contour.
        # All protective neighborhoods overlap. Thus only a lone source
        # with no background occurrence changes. Dividing by exp(H) gives
        # W_i = X_i + exp(-H)*(P_i X_i-X_i). Higher W_S stay products.
        for i, z in enumerate(anchors):
            s = 1 << i
            k = sum(spin.get(b, 0) for b in neighbors(z))
            t = spin[ends[i]] if i < 4 else 1
            projected = scale(table[abs(k)], t if k >= 0 else -t)
            if i == 0:
                naive = add(naive, mul(weight, projected))
            factors[s] = add(factors[s], add(projected, (42*signs[s], 0), -1), reverse)
        log = jet(factors, inverse=True)
        for s in MASKS:
            scalar[s] = add(scalar[s], log[s])
        rows.append((weight, signs, log))

    # Multiply each label also by count to clear the independent-spin mean.
    powers = [count**s.bit_count() for s in MASKS]
    scalar = [scale(scalar[s], powers[s]//count) for s in MASKS]
    reduced, correction = [ZERO]*32, ZERO
    z = raw[0]
    direct = [ZERO, ZERO]
    for weight, signs, log in rows:
        correction = add(correction, mul(weight, log[3]))
        tilted = jet([add(scale(log[s], powers[s]), scalar[s], -1) for s in MASKS])
        for s in MASKS:
            reduced[s] = add(reduced[s], mul(weight, tilted[s]))
        term = weight
        for i in (1, 2, 4, 8):
            term = mul(term, add(scale(z, signs[i]), raw[i], -1))
        direct[0] = add(direct[0], term)
        direct[1] = add(direct[1], term, signs[16])
    assert correction != ZERO  # dropping this overlapping pair changes the integral
    assert naive != scale(raw[1], 42)  # the bare projection misses the background tilt
    assert scalar[1] != ZERO and reduced[1] != scale(raw[1], unit*count)

    # Recombine exp(scalar) with the residual expectation, normalize by Z,
    # and rescale labels by Z. This clears all partition-function divisions.
    prefactor = jet(scalar)
    zp = [ONE]
    for _ in range(5):
        zp.append(mul(zp[-1], z))
    normalized = [ONE]+[ZERO]*31
    for s in range(1, 32):
        result = ZERO
        for a in MASKS:
            if a & s == a:
                result = add(result, mul(prefactor[a], reduced[s ^ a]))
        factor = (unit*count)**s.bit_count()
        assert result == scale(raw[s], factor)
        normalized[s] = mul(zp[s.bit_count()-1], (result[0]//factor, result[1]//factor))
    cumulant = jet(normalized, inverse=True)
    adjusted = cumulant.copy()
    for i in (1, 2, 4, 8):
        adjusted[i] = ZERO
    centered = jet(adjusted)
    assert mul(z, centered[15]) == direct[0] and centered[31] == direct[1]
    assert centered[15] not in (normalized[15], cumulant[15])
    if boundary != "free":
        adjusted[16] = ZERO
        assert jet(adjusted)[31] != centered[31]
    # Convert ratios only for printing. Avoid large integer to float overflow.
    def ratio(a, b):
        return (a[0]/b[0]+sqrt(2)*(a[1]/b[0])) / (1+sqrt(2)*(b[1]/b[0]))
    print(f"{boundary:7s} {len(stars):5d} {ratio(centered[15], zp[4]): .10f} "
          f"{ratio(cumulant[15], zp[4]): .10f} {ratio(centered[31], zp[5]): .10f}")


if __name__ == "__main__":
    print("Exact mixed-jet checks: 4096 configurations, 32 coefficients per case")
    print("pins    stars   centered E4    cumulant E4    centered E4 * spin")
    for case in ("free", "plus", "minus", "switch"):
        check(case)
    print("All checks passed.")
