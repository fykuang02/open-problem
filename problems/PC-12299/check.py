"""Run python check.py (Python >= 3.10, no dependencies).

An exact finite check of one local change of interaction and block centering.
Four square-zero labels couple to X, iY, iZ and XY. Here X,Y are adjacent
spins and Z is either X again or a separated spin. Strip the common phase
i**(# imaginary labels) from every coefficient, and multiply each input by 6.
This leaves integer pairs a+b*sqrt(2) throughout, even at the critical point.
"""
from itertools import product
from math import sqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

ZERO, ONE = (0, 0), (1, 0)


def add(x, y, scale=1):
    return x[0]+scale*y[0], x[1]+scale*y[1]


def mul(x, y):
    return x[0]*y[0]+2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def value(x):  # display only
    return x[0]+sqrt(2)*x[1]


MASKS = range(16)
# In W = exp(L), select the log block A containing the first label of S.
PARTS = [tuple(a for a in range(1, s+1) if a & (s & -s) and a & s == a)
         for s in MASKS]


def logarithm(w):
    out = [ZERO]*16
    for s in range(1, 16):
        out[s] = w[s]
        for a in PARTS[s][:-1]:
            out[s] = add(out[s], mul(out[a], w[s ^ a]), -1)
    return out


def exponential(log):
    out = [ONE]+[ZERO]*15
    for s in range(1, 16):
        for a in PARTS[s]:
            out[s] = add(out[s], mul(log[a], out[s ^ a]))
    return out


def check(w, h, mixed):
    sites = list(product(range(w), range(h)))
    nbr = {(i, j): [(i+1, j), (i-1, j), (i, j+1), (i, j-1)] for i, j in sites}
    pins = {b: (-1 if mixed and (b[0]+2*b[1]) % 3 == 0 else 1)
            for a in sites for b in nbr[a] if b not in nbr}
    edges = [(a, b) for a in sites for b in nbr[a] if b in pins or a < b]
    # Up to a common factor the critical weight is (1+sqrt(2))**agreements.
    weights = [ONE]
    for _ in edges:
        weights.append(mul(weights[-1], (1, 1)))

    x, y, z = ((1, 1), (2, 1), (1, 1)) if h == 3 else ((0, 0), (1, 0), (5, 0))
    # Cutting radius 1, protective radius 2. Only X and distant Z can be
    # disconnected. The two-site even term XY is anchored at Y.
    supports = [(x,), (y,), (z,), (x, y)]
    contacts = [sum(1 << j for j, b in enumerate(supports)
                    if i != j and any(max(abs(p-u), abs(q-v)) <= 4
                                      for p, q in a for u, v in b))
                for i, a in enumerate(supports)]
    m = 2**len(sites)
    scales = [m**s.bit_count() for s in MASKS]
    direct, scalar = [ZERO]*16, [ZERO]*16
    rows, tower = [], {}
    for config in product((-1, 1), repeat=len(sites)):
        spin = pins | dict(zip(sites, config))
        weight = weights[sum(spin[a] == spin[b] for a, b in edges)]

        def projected(site):
            # 6 tanh(Kc * neighbor sum), Kc = log(1+sqrt(2))/2.
            field = sum(spin[b] for b in nbr[site])
            return 0, {-4: -4, -2: -3, 0: 0, 2: 3, 4: 4}[field]

        f = [(6*t, 0) for t in (spin[x], spin[y], spin[z], spin[x]*spin[y])]
        g = [projected(x), projected(y), projected(z), mul((spin[x], 0), projected(y))]
        moments = []
        for s in MASKS:
            raw = changed = ONE
            for i in range(4):
                if s & (1 << i):
                    raw = mul(raw, f[i])
                    changed = mul(changed, f[i] if s & contacts[i] else g[i])
            direct[s] = add(direct[s], mul(weight, raw), scales[s])
            moments.append(changed)
        log = logarithm(moments)
        if z != x:
            assert log[5] == ZERO
        for s in range(1, 16):
            # Uniform-spin scalar, now rescale each label by m to clear /m.
            scalar[s] = add(scalar[s], log[s], scales[s]//m)
        rows.append((weight, log))

        # Condition on every spin except the neighboring pair. Each error
        # D = spin - projection has zero mean. The covariance is nonzero:
        # E[D_x D_y | exterior] = -E[XY - projected(X) projected(Y) | exterior].
        outside = tuple(spin[a] for a in sites if a not in (x, y))
        acc = tower.setdefault(outside, [ZERO]*3)
        dx, dy = (add(f[i], g[i], -1) for i in (0, 1))
        for i, t in enumerate((dx, dy, add(mul(dx, dy), log[3]))):
            acc[i] = add(acc[i], mul(weight, t))
    assert all(row == [ZERO]*3 for row in tower.values())
    if h == 3:  # the two cutting contours involve only variable spins
        assert all(scalar[s] == ZERO for s in MASKS if (s & 7).bit_count() % 2)
        assert scalar[5] != ZERO  # same spin, two distinct source labels
    assert any(t != ZERO for t in scalar)

    # E(exp(scalar) exp(centered log)) vs. direct mixed derivatives.
    tilted = [ZERO]*16
    loss = ZERO
    for weight, log in rows:
        loss = add(loss, mul(weight, log[3]))
        scaled = [add(ZERO, log[s], scales[s]) for s in MASKS]
        jet = exponential([add(scaled[s], scalar[s], -1) for s in MASKS])
        for s in MASKS:
            tilted[s] = add(tilted[s], mul(weight, jet[s]))
    prefactor = exponential(scalar)
    for s in MASKS:
        result = ZERO
        for a in MASKS:
            if a & s == a:
                result = add(result, mul(prefactor[a], tilted[s ^ a]))
        assert result == direct[s]
    assert loss != ZERO and tilted != direct
    gap = value(loss)/(36*value(direct[0]))
    print(f"{w} x {h}, {'mixed' if mixed else 'plus ':5s} pins: "
          f"{m:4d} states, {len(tower):4d} conditioned pairs, "
          f"16 coefficients, pair gap {gap:.8f}")


if __name__ == "__main__":
    print("Exact critical checks in Z[sqrt(2)] (pair gaps rounded for display)")
    print("Pair gap = E[XY] - E[projected(X) projected(Y)].")
    for size in ((4, 3), (7, 1)):
        for boundary in (False, True):
            check(*size, boundary)
    print("All checks passed.")
