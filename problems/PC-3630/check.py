"""Build many independently switchable hexagons. Enumerate honeycomb layers."""
from collections import Counter
from math import comb
from random import Random


def frozen(L, W=0):
    q = L//3 - (L//3-L) % 4
    k = [1]*q
    k[0] = k[1] = 1+(L-3*q)//4
    s = [0]
    for m in k:
        s.append(s[-1]+2*m+1)
    assert s[-1] == L and q % 2 == 0
    a = [(s[j] + (j >= q//2)) % 2 for j in range(q)]
    candidates = [(j, y) for j in range(q) for y in range(L)
                  if (-1)**(s[j]+a[j])*W < 0]
    changed = set(Random(3630*L+W).sample(candidates, abs(W)))

    def move(v, i):
        w = list(v)
        w[i] = (w[i]+1) % L
        return tuple(w)

    base, switches = set(), []
    for j in range(q):
        for y in range(L):
            z = (s[j]-y) % L
            phase = a[j] ^ ((j, y) in changed)
            allow = ((j, y) not in changed and
                     all(((j+1) % q, (y+dy) % L) not in changed for dy in (1, 2)))
            for x in range(phase, L, 2):
                base.add(((x, y, z), 0))
                if allow and k[j] == 1 and a[j] != a[(j+1) % q]:
                    even, odd = sorted([x, (x+1) % L], key=lambda t: t % 2)
                    b = (even, y, z)
                    c = (odd, y, z)
                    old = {((x, y, z), 0), (move(b, 2), 1), (move(c, 1), 2)}
                    new = {((x, (y+1) % L, (z+1) % L), 0), (b, 2), (c, 1)}
                    switches.append((old, new))
            for i in range(k[j]):
                for x in range(L):
                    base.add(((x, y, (z+1+2*i) % L), 1+x % 2))
    initial = sum(k[j] == 1 and a[j] != a[(j+1) % q] for j in range(q))*L*L//2
    assert initial >= (q-4)*L*L//2
    assert len(switches) >= initial-3*L*abs(W)//2

    def vertices(edges):
        return [w for u, d in edges for w in (u, move(u, d))]

    def signed(edges):
        return tuple(sum((-1)**sum(u) for u, d in edges if d == i) for i in range(3))

    assert len(base)*2 == len(set(vertices(base))) == L**3
    assert signed(base) == (L*W, 0, 0)
    # Check each individual cut as well as the global signed sum.
    cuts = [[0]*L for _ in range(3)]
    for u, axis in base:
        cuts[axis][u[axis]] += (-1)**sum(u)
    assert cuts == [[W]*L, [0]*L, [0]*L]
    touched = set()
    union = set(base)
    for old, new in switches:
        points = set(vertices(old))
        assert old <= base and not old & new
        assert len(points) == 6 and points == set(vertices(new))
        assert not touched & points and signed(old) == signed(new)
        touched |= points
        union |= new
    # The union even includes both alternative edge sets at each switch.
    for u, d in union:
        assert all((move(u, i), d) not in union for i in range(3) if i != d)
    if W == 0:
        print('L', L, 'stripes', q, 'independent switches', len(switches),
              'vertices', len(touched), 'union: no opposite plaquette edges')


def honeycomb(L):
    n = L*L
    options = [(x, x-x%L+(x+1)%L, (x+L)%n) for x in range(n)]
    states = {}

    def extend(cells, taken):
        i = len(cells)
        if i == n:
            counts = tuple(cells.count(j) for j in range(3))
            assert all(c % L == 0 for c in counts)
            states[cells] = tuple(c//L for c in counts)
            return
        for j, v in enumerate(options[i]):
            if not taken >> v & 1:
                extend(cells+(j,), taken | (1 << v))

    extend((), 0)
    graph = {p: set() for p in states}
    for p in graph:
        for i in range(n):
            x, y = options[i][1:]
            if (p[i], p[x], p[y]) != (1, 2, 0):
                continue
            other = list(p)
            other[i], other[x], other[y] = 2, 0, 1
            other = tuple(other)
            assert states[p] == states[other]
            graph[p].add(other)
            graph[other].add(p)
    remaining = set(states)
    components = Counter()
    while remaining:
        p = remaining.pop()
        components[states[p]] += 1
        queue = [p]
        while queue:
            u = queue.pop()
            nxt = graph[u] & remaining
            queue.extend(nxt)
            remaining -= nxt
    assert len(components) == comb(L+2, 2)
    for k, c in components.items():
        assert c == (1 if min(k) else comb(L, max(k)))
    print('layer L', L, 'states', len(states), 'components', sum(components.values()),
          'sectors', len(components))


for size in [18, 20, 22, 24, 26, 28, 30, 32]:
    frozen(size)
for size in range(18, 43, 2):
    for winding in (-2*size, 1, 2*size):
        frozen(size, winding)
print('39 axial tests L=18,20,...,42 with W_x=-2L,1,2L: all cuts and switch unions verified')
for size in [4, 5]:
    honeycomb(size)
