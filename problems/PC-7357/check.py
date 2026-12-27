"""Finite certificate and small-cube checks. Use standard Python with assertions on."""
from itertools import product
from math import log

# A signed first side distinguishes the left (-5) and right (+5) end boxes.
# Each word records the short axis at successive least uncovered voxels.
# Order is (even choices, odd choices), default first on each side.
WORDS = {
    (4, 6, 6): (
        ('zxxzxzxzxxxyyzyzzzzzzyzyyzzzzxxxxxxx', 'zxxzxzxzzxxzyyzyzzzzzyyyzzzzzzxxxxxx', 'zxxzzxzxxxxyyzyzzzzzzyzyyzzzzxxxxxxx', 'zxxzzxzxzxxzyyzyzzzzzyyyzzzzzzxxxxxx'),
        ('yxyxxyzxxzyyyyzyyzzzyyyyyyzzyyyxxxxx', 'yxyxxyxxxyyyyzyyzzzzyzyyyyyyyyxxxxxx'),
    ),
    (4, 6, 8): (
        ('zxxxzxzyxzxzxxzyyyyzyyzzzzyzyyyyzzzyzzzyxxxxxxxx',),
        ('yxxyxxyyxxxxyyyyyyzyyyzzzzyyzyyyyyyyyyyyxxxxxxxx',),
    ),
    (4, 8, 6): (
        ('zxxzxzxzxzxzzxxzyyzyzzzzzzzzzyyyzzzzzzzzxxxxxxxx',),
        ('yyyxxxxzxzxxxyyyzyyzzyzzzzzzyzyyyyyzzyyyxxxxxxxx',),
    ),
    (4, 8, 8): (
        ('zyxyzxxzyzxzxzzzzxxzzzyyyyzyyzzzzzzzyyyzyyzzyzzzzzzzzzyyyxxxxxxx',),
        ('yyyyxxxxxzyxzxzxxzyyyyyzyyyzzyyzzzzyzyyyyyyyyzyzzzyyyyyxxxxxxxxx',),
    ),
    (-5, 6, 6): (
        ('yyyzxxzzxxzyyyzxzzxzyxyzzxzzxyyyxxxxyxxxxxxxx',),
        ('xxxzxxzxxxzyyzxxxxzzyyyyxxxyyzyyzzxxzzzyyxxxx',),
    ),
    (-5, 6, 8): (
        ('xyyxxxxxxxxxyyyyzxxxzzxxxzyyxxzzxxzzxxyyyyzxxzzxxzyyyyxxxxxx',),
        ('xxxxxxxxxxxxzyyyzxxxzzxyxzxzyyzyyzzyzzzyyyzyyyzzzyzzyyxxxxxx',),
    ),
    (-5, 8, 6): (
        ('xxxxxxxxxxxxyyyzxxzzxzxzxxzyyyyyzyzzzzzyyyyyyzzzzzzyyyxxxxxx',),
        ('xxxzxxzzxxzxxxzyyzxxxxxxzzyyyyxxxxxxyyzyyzzxxzzxxzzzyyxxxxxx',),
    ),
    (-5, 8, 8): (
        ('xxxxxxxxxxxxxxxxyyyyzxyxzxzxzxyxxxxyyyyyyzyyzzyzzzzyyzyyyyyyyzyzzzyyyyyxxxxxxxxx',),
        ('xxxxxxxxxxxxxxxxzyyyzzxxzzzzxzxzzxxxzzyyyyyzyzzzzzzyzyyzyyyzzzzzzzzzzzyyyxxxxxxx',),
    ),
    (5, 6, 6): (
        ('xyxxxxxxxyyyzxxzzxxzyyxzzxzzxyyyzxzzxzyyyxxxx',),
        ('zyyzxxzzxxzzyyyyxxyyzyyzxxxzzyyxxzzxxxxxxxxxx',),
    ),
    (5, 6, 8): (
        ('xyyxzxzxxzxzxxyyyyxyxxxxyyyyyzyyzzxxzzzyyyyyyxzzxyyxxxxxxxxx',),
        ('zyyyzxxxzzxyxzxzyyzyyzzyzzzyyyzyyyzzzyzzyyxxxxxxxxxxxxxxxxxx',),
    ),
    (5, 8, 6): (
        ('xxxxxxxxxxxxyyyxxxxzxzxxxyyyzyyzzyzzzzzzyzyyyyyzzyyyxxxxxxxx',),
        ('xxxyyyzxxzyyyxxxzxxzzxzzxxzyyzyzzxzzxzzzyyyzzyxxyzzxxxxxxxxx',),
    ),
    (5, 8, 8): (
        ('xxxxxxxxxxxxxxxxyyyyxxxxxzyxzxzxxzyyyyyzyyyzzyyzzzzyzyyyyyyyyzyzzzyyyyyxxxxxxxxx',),
        ('xxxxxxxxxxxxxxxxzxxyzxzxyzzxzzxzxxzxzyyyyzyyzzzzzzzzyzyyyzyzzyzzzzzzzyyxxxxxxxxx',),
    ),
}

BASE = (4, 6, 6)


def voxels(box):
    return set(product(*(range(abs(m)) for m in box)))


def slab(d, p):
    return set(product(*(range(x, x + 1 + (k != d)) for k, x in enumerate(p))))


def decode(box, word):
    free = voxels(box)
    tiles = set()
    for c in word:
        d = 'xyz'.index(c)
        p = min(free)
        cells = slab(d, p)
        assert cells <= free
        free -= cells
        tiles.add((d, p))
    assert not free
    for d, p in tiles:
        q = tuple(x + (i == d) for i, x in enumerate(p))
        assert (d, q) not in tiles
    return {(k, s): {p[:k] + p[k+1:] for d, p in tiles
                     if k == d and p[k] == (abs(box[k])-1)*s}
            for k in range(3) for s in (0, 1)}


def check_faces():
    assert set(WORDS) == set(product((-5, 4, 5), (6, 8), (6, 8)))
    assert list(map(len, WORDS[BASE])) == [4, 2]
    faces = {}
    for a, groups in WORDS.items():
        assert len(groups) == 2
        for c, words in enumerate(groups):
            assert words and len(set(words)) == len(words)
            faces[a, c] = [decode(a, w) for w in words]
    count = 0
    for k, a, b, c in product(range(3), WORDS, WORDS, range(2)):
        if any(a[j] != b[j] for j in range(3) if j != k):
            continue
        if k == 0 and (a[0], b[0]) not in [(-5, 4), (4, 4), (4, 5)]:
            continue
        if k and a[k] == b[k] == 8:
            continue
        L, R = faces[a, c], faces[b, 1-c]
        # Choices beyond the default require exclusively BASE neighbors.
        if a != BASE or b != BASE:
            L, R = L[:1], R[:1]
        for A, B in product(L, R):
            assert A[k, 1].isdisjoint(B[k, 0])
            count += 1
    print("frozen words", sum(map(len, faces.values())), "ordered face tests", count)


def cuts(n):
    x = [4]*(n//4) if n%4 == 0 else [-5]+[4]*((n-10)//4)+[5]
    b = (n//2) % 3
    a = (n-8*b)//6
    y = [8, 6]*b + [6]*(a-b)
    assert sum(map(abs, x)) == sum(y) == n
    return x, y, y


def powers(n):
    # Count sites with BASE and only BASE neighbors by Cartesian product.
    counts = [1, 0]
    for base, line in zip(BASE, cuts(n)):
        r = [0, 0]
        for j, w in enumerate(line):
            if all(x == base for x in line[max(0,j-1):j+2]):
                r[j%2] += 1
        e, o = counts
        counts = [e*r[0] + o*r[1], e*r[1] + o*r[0]]
    return 2*counts[0]+counts[1]


def small_cube(n):
    full = voxels((n,)*3)
    sols = set()

    def visit(rem, tiling):
        if not rem:
            sols.add(frozenset(tiling))
            return
        p = min(rem)
        for d in range(3):
            cells = slab(d, p)
            if cells <= rem:
                visit(rem - cells, tiling + [(d, p)])
    visit(full, [])
    # For each possible pair removal, group the completions sharing its
    # complement and cube. The flip graph is the union of these triangles.
    groups = {}
    for tiling in sols:
        for d, p in tiling:
            q = tuple(x + (i == d) for i, x in enumerate(p))
            if (d, q) in tiling:
                key = p, tiling - {(d, p), (d, q)}
                groups.setdefault(key, []).append(tiling)
    adj = {s: set() for s in sols}
    for g in groups.values():
        assert len(g) == 3
        for u in g:
            adj[u].update(g)
    stack = [next(iter(sols))]
    seen = set(stack)
    while stack:
        for v in adj[stack.pop()] - seen:
            stack.append(v)
            seen.add(v)
    assert seen == sols
    print("N", n, "tilings", len(sols), "components 1, p = 1",
          "entropy per voxel", format(log(len(sols))/n**3, '.10f'))
    return len(sols)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    check_faces()
    print("N and base-two log of certified singleton count",
          [(n, powers(n)) for n in [28, 30, 32, 36, 48, 60, 120]])
    print('singleton entropy lower bound', format(log(8)/288, '.10f'))
    small_cube(2)
    z4 = small_cube(4)
    print('collision rate upper bound', format(2*(log(3)/4-log(z4)/64), '.10f'))

def plane_check():
    from fractions import Fraction
    u = Fraction(67, 200)
    r = u
    for _ in range(4):
        r = u*(2+r)
    assert r < 1
    print("planar branch bound", r, float(r))
    # Independent exact upper check on every subset of the 4 x 4 grid.
    # Scale the partition function of a k-site set by 200^floor(k/2).
    g = [1]
    for mask in range(1, 1 << 16):
        i = (mask & -mask).bit_length()-1
        v = 0
        for cells, factor in [(3, 67), (17, 67), (51, 67*200)]:
            if i%4 == 3 and cells != 17:
                continue
            m = cells << i
            if mask & m == m:
                v += factor*g[mask ^ m]
        assert v <= 200**(mask.bit_count()//2)
        g.append(v)
    print("planar subsets", len(g), "OK")
    return float(u)


if __name__ == '__main__':
    u = plane_check()
    print('improved collision rate bound', format(2*(-log(u)/4-log(z4)/64), '.10f'))
