"""Exact finite checks for field.md. Run with python -I check_field.py."""

from fractions import Fraction as F
from itertools import product
from math import prod


def check(truth, *context):
    if not truth:
        raise ArithmeticError(context)


def pieces(mask):
    part = mask
    while part:
        yield part
        part = (part - 1) & mask


def test(n, bonds, partners, label):
    """Each bond (a,b,p,q) means exp(2 K_ab) = p/q."""
    whole = (1 << n) - 1
    sites = {mask: [x for x in range(n) if mask >> x & 1]
             for mask in range(whole + 1)}
    every = sites[whole]
    z2, rows, pair, fourth, variance, connected, losses, sizes = ({} for _ in range(8))
    nt, nr = 0, 0
    for mask, nodes in sites.items():
        edges = [(a, b, p, q) for a, b, p, q in bonds if a in nodes and b in nodes]
        spins = []
        for bits in product((-1, 1), repeat=len(nodes)):
            v = dict(zip(nodes, bits))
            spins.append(tuple(v.get(x, 0) for x in every))
        w = [prod(p if v[a] == v[b] else q for a, b, p, q in edges) for v in spins]
        norm = sum(w)
        z2[mask] = F(norm**2, 4**len(nodes) * prod(p*q for _, _, p, q in edges))
        data = [(v, h, sum(v)) for v, h in zip(spins, w)]
        pair[mask] = g = [[F(sum(h*v[x]*v[y] for v, h, _ in data), norm)
                           for y in every] for x in every]
        rows[mask] = q = [sum(row) for row in g]
        variance[mask] = sum(q)
        bubble = max(sum(c*c for c in row) for row in g)
        for b in nodes:
            nr += 1
            d = 3*q[b]*sum(q) - F(sum(h*v[b]*m**3 for v, h, m in data), norm)
            fourth[mask, b] = d
            for t in set(q) - {0}:
                nt += 1
                mass = sum(g[b][x] for x in nodes if q[x] >= t)
                check(4*bubble*d >= t**3*mass, "(2)", mask, b, t)
            mean = sum(g[b][x]*q[x] for x in nodes) / q[b]
            check(27*bubble*d >= 2*q[b]*mean**3, "(3)", mask, b)

            # Extract the root component of the marked double current.
            # Its exterior has vacuum weight Z^2 on the complement.
            law = {mask ^ c: connected[c, b] * z2[mask ^ c]
                   for c in pieces(mask) if c != mask and b in sites[c]}
            connected[mask, b] = z2[mask]*q[b] - sum(law.values())
            law[0] = connected[mask, b]
            law = {h: value/z2[mask] for h, value in law.items() if value}
            check(min(law.values()) > 0 and sum(law.values()) == q[b], "mass", mask, b)
            sizes[mask, b] = sum(m*(len(nodes)-len(sites[h])) for h, m in law.items())/q[b]
            check(sizes[mask, b] == mean, "component size", mask, b)
            kernel = [[sum(m*(g[x][y]-pair[h][x][y]) for h, m in law.items())
                       for y in every] for x in every]
            losses[mask, b] = kernel
            for x, y in product(nodes, repeat=2):
                cov = F(sum(wt*v[b]*v[x]*v[y]*m for v, wt, m in data), norm) - q[b]*g[x][y]
                check(cov >= 0 and kernel[x][y] >= 0
                      and 2*kernel[x][y] + cov == g[b][x]*q[y]+g[b][y]*q[x],
                      "(8)", mask, b, x, y)
            check(2*sum(map(sum, kernel)) == d, "summed (8)", mask, b)

    for b in partners:
        a = 0
        s, d4 = q[a], fourth[whole, a]
        check(all(x == s for x in q), "transitive row sums")
        ell = s**3 / bubble
        check(s*ell/4 <= d4 <= 12*s*ell, "(4) D4", b)
        cov2, cov4 = [F(sum(h*v[a]*v[b]*m**k for v, h, m in data), norm)
                      - g[a][b]*F(sum(h*m**k for _, h, m in data), norm)
                      for k in (2, 4)]
        A = cov2 / (2*s*s)
        Q = (6*variance[whole]*cov2 - cov4)/(8*s*d4)
        mu = {whole ^ c: connected[c, a]*z2[whole ^ c]/(z2[whole]*s)
              for c in pieces(whole) if a in sites[c] and connected[c, a]}
        L = {h: variance[whole] - variance[h] for h in mu}
        Y = {h: rows[h][b]/s for h in mu}
        check(sum(mu.values()) == 1 and sum(mu[h]*Y[h] for h in mu) == A, "(4) A")
        check(4*d4*Q == sum(mu[h]*(fourth.get((h, b), 0) + 6*s*Y[h]*L[h]) for h in mu),
              "(4) Q", b)
        for l in set(L.values()):
            lower_tail = sum(mu[h] for h in mu if L[h] <= l)
            check(lower_tail**3 <= 3**3*1296*l/ell, "(5) relaxed", b, l)
        for lam in set(g[a]):
            # Each tested pair has a reflection exchanging the two roots.
            D = [z for z in every if max(g[a][z], g[b][z]) <= lam]
            if sum(g[a][z] for z in D) < s/2:
                continue
            mass = sum(mu[h]*sum(pair[h][b][z] for z in D) for h in mu)/s
            check(4*mass >= A, "(6)", b, lam)
            check((12352*Q/A)**4 >= min(1, (A*bubble/(528*lam*s))**3), "(7)", b, lam)
        total = 0
        for x, y in product(every, repeat=2):
            p = sum(mu[h]*(6*Y[h]*(g[x][y]-pair[h][x][y])
                           + (2*losses[h, b][x][y]/s if b in sites[h] else 0)) for h in mu)
            check(0 <= p <= min(8*A*g[x][y], 3*(g[a][x]+g[a][y])+g[b][x]+g[b][y]),
                  "(9)", b, x, y)
            total += p
        check(s*total == 4*d4*Q, "summed (9)", b)
        conditional = sum(mu[h]*Y[h]*sizes.get((h, b), 0) for h in mu)/A
        check(648*s**3*Q >= A*conditional**3, "(10)", b)
    print(f"{label}: {nr} rooted graphs, {nt} thresholds, {len(partners)} bond tests")


def obstruction(n):
    """Weighted five-site example. Bond parameters are tanh(K) here."""
    bonds = {(0, 1): F(1, n), (0, 2): F(1, n), (1, 3): F(1, n),
             (2, 3): F(1, n), (2, 4): F(1, n), (1, 4): F(1, n*n)}
    weights = (1, 1, n**3, n**5, 1)
    z2, conn, pair, row = {}, {}, {}, {}
    for mask in range(32):
        nodes = [x for x in range(5) if mask >> x & 1]
        edges = [(a, b, t) for (a, b), t in bonds.items() if a in nodes and b in nodes]
        norm = num = q0 = q4 = F(0)
        for bits in product((-1, 1), repeat=len(nodes)):
            v = [0]*5
            for x, spin in zip(nodes, bits):
                v[x] = spin
            total = sum(w*x for w, x in zip(weights, v))
            mass = prod(1+t*v[a]*v[b] for a, b, t in edges)
            norm += mass
            num += mass*v[1]*v[4]
            q0 += mass*v[0]*total
            q4 += mass*v[4]*total
        z2[mask] = (norm/2**len(nodes))**2 / prod(1-t*t for _, _, t in edges)
        pair[mask], row[mask] = num/norm, q4/norm
        if mask & 1:
            conn[mask] = z2[mask]*q0/norm - sum(conn[c]*z2[mask ^ c]
                for c in pieces(mask) if c & 1 and c != mask)
    law = {31 ^ c: w*z2[31 ^ c]/(z2[31]*q0/norm) for c, w in conn.items() if w}
    check(sum(law.values()) == 1 and min(law.values()) > 0, "weighted mass", n)
    check({31 ^ h for h in law if pair[h]} == {1, 5, 13}, "surviving sets", n)
    ex = sum(p*pair[h] for h, p in law.items())
    ey = sum(p*row[h] for h, p in law.items())
    exy = sum(p*pair[h]*row[h] for h, p in law.items())
    return exy/(ex*ey)


if __name__ == "__main__":
    test(5, [(0, 1, 7, 4), (1, 2, 5, 3), (0, 2, 3, 2), (2, 3, 9, 4)],
         [], "asymmetric with isolated site")
    test(6, [(x, (x+1) % 6, 7, 5) for x in range(6)], [1, 2, 3], "cycle")
    test(6, [(3*j+x, 3*j+(x+1) % 3, 9, 4) for x in range(3) for j in range(2)]
         + [(x, x+3, 7, 6) for x in range(3)], [1, 3, 4], "weighted prism")
    test(8, [(x, x ^ step, p, q) for x in range(8)
             for step, p, q in ((1, 5, 4), (2, 3, 2), (4, 5, 2)) if x < x ^ step],
         [1, 2, 4, 7], "weighted cube")
    previous = F(1)
    for n in (8, 16, 32, 64, 128):
        ratio = obstruction(n)
        check(0 < ratio < previous and ratio < F(8, n), "example (11)", n, ratio)
        previous = ratio
        print(f"(11) n={n}, ratio={float(ratio):.6g}")
