"""Unequal horizontal and vertical interactions on a 13-by-2 free graph.
Use exact integer arithmetic. This checks signs, not infinite-volume decay."""
from itertools import product


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def transform(values, n):
    # Product of vertical edge kernels, no common weight factors.
    out = values.copy()
    for j in range(n):
        bit = 1 << j
        for i in range(len(out)):
            if not (i & bit):
                x, y = out[i], out[i + bit]
                out[i], out[i + bit] = 3*x + y, x + 3*y
    return out


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def walsh_moments(values):
    """Sum each spin monomial against the supplied one-layer weights."""
    row = list(values)
    stride = 1
    while stride < len(row):
        for start in range(0, len(row), 2*stride):
            for i in range(start, start+stride):
                a, b = row[i], row[i+stride]
                row[i], row[i+stride] = a+b, a-b
        stride *= 2
    return row


def walsh_reference():
    """Re-enumerate one layer with bits and join via the vertical bond expansion."""
    steps = (1, -1, 1j, -1j)
    centers = (0,) + steps
    sites = set(centers) | {x+e for x in steps for e in steps}
    n = len(sites)
    index = {p: i for i, p in enumerate(sorted(sites, key=lambda z: (z.imag, z.real)))}
    edges = [(index[p], index[p+e]) for p in sites for e in (1, 1j) if p+e in sites]
    require((n, len(edges)) == (13, 16), 'reference graph')
    obs = {p: [] for p in centers}
    weight = []
    for state in range(1 << n):
        bits = [(state >> i) & 1 for i in range(n)]
        weight.append(1 << sum(bits[i] == bits[j] for i, j in edges))
        for p in centers:
            # The two horizontal agreement counts minus the two vertical
            # agreement counts within a layer equal D, including its factor 1/2.
            obs[p].append(sum((1 if e.real else -1) for e in steps
                              if bits[index[p]] == bits[index[p+e]]))

    # Each vertical factor is 2 + spin_lower * spin_upper. Choosing the
    # spin product on a subset A leaves a coefficient 2**(n-|A|).
    def join(f, g):
        return sum(a*b*(1 << (n-k.bit_count())) for k, (a, b) in enumerate(zip(f, g)))

    base = walsh_moments(weight)
    probes = {p: walsh_moments(w*t for w, t in zip(weight, o)) for p, o in obs.items()}
    z = join(base, base)
    means = {p: join(f, base) for p, f in probes.items()}
    result = {}
    for p, q in product(centers, repeat=2):
        same = join(walsh_moments(w*u*v for w, u, v in zip(weight, obs[p], obs[q])), base)
        cross = join(probes[p], probes[q])
        # Form each centered term before taking the sum and difference.
        within = z*same - means[p]*means[q]
        between = z*cross - means[p]*means[q]
        result[p, q, 1] = within + between
        result[p, q, -1] = within - between
    return z, result


def check():
    # exp(2a)=2 inside a diamond, exp(2c)=3 between the copies.
    sites = [(x, y) for x, y in product(range(-2, 3), repeat=2) if abs(x)+abs(y) <= 2]
    centers = [(x, y) for x, y in sites if abs(x)+abs(y) <= 1]
    n = len(sites)
    edges = [(x, y) for x in sites for y in sites
             if x < y and abs(x[0]-y[0])+abs(x[1]-y[1]) == 1]
    weights = []
    obs = {z: [] for z in centers}
    for state in product((-1, 1), repeat=n):
        s = dict(zip(sites, state))
        weights.append(2**sum(s[i] == s[j] for i, j in edges))
        for x, y in centers:
            obs[x, y].append(s[x, y]*(s[x+1, y]+s[x-1, y]-s[x, y+1]-s[x, y-1])//2)
    t = transform(weights, n)
    z = dot(weights, t)
    # Check the vertical transformation against selected direct rows.
    for i in (0, 7, 1367, 2**n-1):
        direct = sum(w*3**(n-(i ^ j).bit_count()) for j, w in enumerate(weights))
        require(direct == t[i], 'vertical kernel')
    weighted = {x: [w*d for w, d in zip(weights, obs[x])] for x in centers}
    means = {x: dot(weighted[x], t) for x in centers}
    require(means[0, 0] == 0 and means[1, 0] == -means[0, 1] != 0, 'boundary bias')
    transfer = {x: transform(weighted[x], n) for x in centers}
    z_ref, reference = walsh_reference()
    require(z == z_ref, 'Walsh partition sum')
    tested = set()
    for sign in (1, -1):
        def cov(x, y):
            # Unnormalized covariance of D_lower + sign * D_upper, divided by two.
            same = sum(w*a*b for w, a, b in zip(t, weighted[x], obs[y]))
            across = dot(weighted[x], transfer[y])
            return z*(same + sign*across) - (1+sign)*means[x]*means[y]

        for x, y in product(centers, repeat=2):
            key = (complex(*x), complex(*y), sign)
            require(cov(x, y) == reference[key], ('Walsh covariance', key))
            tested.add(key)
        require(cov((0, 0), (0, 0)) > 0, 'vertical mode')
        for j in (-1, 1):
            ex, ey = (1, 0), (0, j)
            mx, my = (-1, 0), (0, -j)
            require(cov(ex, mx) > 0 and cov(ey, my) > 0, 'even axis mirror')
            # Reflection across x+j*y=0 exchanges ex with my, ey with mx.
            a, b = -cov(ex, my), -cov(ex, mx)
            c, d = -cov(ey, my), -cov(ey, mx)
            require(a == d > 0 and b == c and a*d > b*c, 'odd diagonal Gram matrix')
    require(tested == set(reference), 'all ordered covariance entries')
    print('Contrast (5): 2 vertical modes, 4 positive diagonal determinants, axis signs, 4 direct kernel rows')
    print(f'Walsh expansion: exact partition sum and {len(tested)} centered covariance entries')


if __name__ == '__main__':
    check()
