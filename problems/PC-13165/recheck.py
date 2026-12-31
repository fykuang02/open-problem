"""Independent C4 tests. Standard Python, exact integer weights.

The 3 x 2 x 2 free sites have plus pins on the left and minus elsewhere.
Expose against a flat cut and a stepped one. Group partial observations by
the signs seen. Reconstruct every conditional distribution from scratch
and compare each configuration likelihood to the all-minus kernel.
"""
from collections import Counter, defaultdict
from itertools import product

V = tuple(product(range(3), range(2), range(2)))
D = frozenset(V)
target = (2, 1, 1)
LAMBDA = 2**18


def adj(v):
    for j in range(3):
        for s in (-1, 1):
            yield tuple(x + s * (k == j) for k, x in enumerate(v))


N = {v: frozenset(adj(v)) for v in V}
pins = frozenset().union(*N.values()) - D
positive = frozenset(v for v in pins if v[0] < 0)
edges = {(v, u) for v in V for u in N[v] if u in pins or v < u}


def check(ok):
    if not ok:
        raise ArithmeticError("independent comparison failed")


def explore(plus, search):
    queue = sorted(v for v in search if N[v] & positive)
    seen = set()
    for v in queue:
        if v in seen:
            continue
        seen.add(v)
        if v in plus:
            queue.extend(sorted(N[v] & search - seen))
    return frozenset(seen)


def component(v, plus):
    if v not in plus:
        return set()
    todo = {v}
    reached = set()
    while todo:
        w = todo.pop()
        reached.add(w)
        todo.update((N[w] & plus) - reached)
    return reached


def assignments(dom):
    sites = sorted(dom)
    for bits in product((False, True), repeat=len(sites)):
        yield frozenset(v for v, x in zip(sites, bits) if x)


def weight(links, plus):
    return LAMBDA ** sum((v in plus) == (u in plus) for v, u in links)


def trial(search):
    histories = defaultdict(dict)
    for plus in assignments(D):
        seen = explore(plus, search)
        path = component(target, plus)
        hits = any(N[u] & positive for u in path)
        histories[seen, seen & plus][plus - seen] = (weight(edges, plus | positive), hits)
    stats = Counter()
    for (seen, src), observed in histories.items():
        rem = D - seen
        check(target in rem and all(not (N[v] & positive) for v in rem))
        links = {(u, v) for u, v in edges if u in rem or v in rem}
        contacts = sum(len(N[v] & src) for v in rem)
        ratio = LAMBDA ** (2 * contacts)
        exits = {v for v in rem if N[v] & src}
        full = dict()
        reset = dict()
        for A in assignments(rem):
            full[A] = weight(links, A | src)
            reset[A] = weight(links, A)
            check(observed[A][1] == bool(component(target, A) & exits))
        z, z0 = sum(full.values()), sum(reset.values())
        final = sum(v[0] for v in observed.values())
        for A in full:
            check(observed[A][0] * z == full[A] * final)
            check(full[A] * z0 <= ratio * reset[A] * z)
            stats['tested'] += 1
            stats['changed'] += full[A] * z0 != reset[A] * z
    check(stats['tested'] == 4096 and stats['changed'] > 0)
    print(len(histories), "histories,", stats['tested'], "completions,", stats['changed'], "changed likelihoods")


if __name__ == "__main__":
    trial({v for v in D if v[0] < 2})
    trial({v for v in D if v[0] + v[1] < 2})
