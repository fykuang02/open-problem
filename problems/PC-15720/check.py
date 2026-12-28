"""Enumerate synthetic reversible chains to test factors and stopping times."""

from math import exp, isclose, sqrt


M = 8
I = range(M + 1)
theta = exp(-1)


def chain(weights):
    """Uniform +/-1 proposals, with rejected out-of-range moves."""
    pi = [w / sum(weights) for w in weights]
    rows = []
    for x in I:
        row = [(z, 0.5 * min(1, pi[z] / pi[x])) for z in (x-1, x+1) if z in I]
        row.append((x, 1 - sum(p for z, p in row)))
        rows.append(row)
    for x in I:
        for z, p in rows[x]:
            assert isclose(pi[x]*p, pi[z]*dict(rows[z])[x])
    return pi, rows


def evaluate(eps):
    # Two equally probable environments. Each has two wells.
    ensembles = [chain([a, a] + [eps]*(M-3) + [b, b])
                 for a, b in ((1, 1), (2, 0.5))]
    variance = cost = cut_variance = flux = cross = 0.0
    static = between = mean = full_cut = full_cross = 0.0
    modes = []
    for pi, rows in ensembles:
        Q = [[1 - abs(x-y)/M for x in I] for y in I]
        H = [[int(q >= 0.5) for q in line] for line in Q]
        mu = sum(pi[x]*pi[y]*Q[y][x] for x in I for y in I)
        eta = sum(pi[x]*pi[y]*H[y][x] for x in I for y in I)
        mean += mu/2
        between += mu**2/2
        full_cut += eta*(1-eta)/2
        for y in I:
            qbar = sum(pi[x]*Q[y][x] for x in I)
            hbar = sum(pi[x]*H[y][x] for x in I)
            f = [q - qbar for q in Q[y]]
            modes.append((rows, [pi[x]*pi[y]*f[x]/2 for x in I], f))
            for x in I:
                w = pi[x]*pi[y]/2
                h = H[y][x]-hbar
                static += w*(Q[y][x]-mu)**2
                full_cross += w*(Q[y][x]-mu)*(H[y][x]-eta)
                variance += w*f[x]**2
                cut_variance += w*h**2
                cross += w*f[x]*h
                for z, prob in rows[x]:
                    cost += M*M*w*prob*(Q[y][z]-Q[y][x])**2/2
                    flux += w*prob*(H[y][z] != H[y][x])
    between -= mean**2
    assert static/2 <= variance <= static and full_cut/2 <= cut_variance <= full_cut
    r = abs(cross)/sqrt(variance*cut_variance)
    assert 1-r*r <= 2*(1-full_cross**2/(static*full_cut)) + 1e-12
    delta = cost/(M*M*variance)
    first = (1-theta)*M*variance/cost
    second = 2*cut_variance/(M*flux)*max(0, r-sqrt(theta+delta))**2

    # Direct matrix powers, visiting every integer lag to the first crossing.
    for n in range(100000):
        corr = sum(sum(w[x]*g[x] for x in I) for rows, w, g in modes)/variance
        if n == 1:
            assert isclose(1-corr, delta)
        assert corr + 1e-11 >= 1-n*delta
        bound = max(0, r-sqrt((n-n%2)*flux/(2*cut_variance)))**2 - (n%2)*delta
        assert corr + 1e-11 >= bound
        if corr <= theta:
            break
        modes = [(rows, w, [sum(p*g[z] for z, p in row) for row in rows])
                 for rows, w, g in modes]
    else:
        raise RuntimeError("insufficient lag range")
    assert n/M >= max(first, second)
    print(f"{eps:7g} {M*static:9.6f} {M*between:9.6f} {M*variance:9.6f}"
          f" {cost:9.6f} {flux:10.7f} {r*r:9.6f} {first:9.4f}"
          f" {second:9.4f} {n:7d} {n/M:10.3f}")


if __name__ == "__main__":
    print("Synthetic reversible chains only. No liquid data.")
    print("    eps         S  disorder       M*V         D          p       r^2"
          "    bound1    bound2       n     sweeps")
    for depth in (0.1, 0.02, 0.004, 0.001):
        evaluate(depth)
    print("Passed centering, variance, one-move and all pre-crossing lag checks.")
