"""Exact, deterministic checks on selected finite graphs. Python 3.9+."""
from functools import lru_cache
from itertools import product, combinations


def optimum(edges, deleted=()):
    # Branch over all matchings at a remaining vertex of minimum current degree.
    adj = {}
    for a, b, w in edges:
        assert a != b and w >= 0
        adj.setdefault(a, []).append((b, w))
        adj.setdefault(b, []).append((a, w))

    @lru_cache(None)
    def rec(nodes):
        if not nodes:
            return 0
        a = min(nodes, key=lambda u: (sum(v in nodes for v, _ in adj[u]), u))
        remain = nodes - {a}
        values = [rec(remain)]
        for v, w in adj[a]:
            if v in remain:
                values.append(w + rec(remain - {v}))
        return max(values)

    answer = rec(frozenset(adj).difference(deleted))
    rec.cache_clear()
    return answer


def tree(start, a, b, fanout):
    gap = b - a
    length = 2 * ((a + gap - 1) // gap) + 1
    roots = (start, start + 1)
    nxt = start + 2
    level = roots
    edges = []
    for i in range(length):
        children = []
        for v in level:
            for _ in range(fanout):
                edges.append((v, nxt, a if i % 2 == 0 else b))
                children.append(nxt)
                nxt += 1
        level = children
    return roots, level, edges, nxt


def test_tree():
    tests = 0
    for a, b, fan in [(1, 2, 1), (2, 3, 1), (4, 5, 1), (10, 11, 1), (1, 2, 2)]:
        roots, leaves, edges, z = tree(0, a, b, fan)
        for w, x, y in product((0, 1, 2, 11, 40), repeat=3):
            graph = edges + [(leaves[0], leaves[-1], w),
                             (leaves[0], z, x), (z, leaves[-1], y)]
            if fan == 2:
                graph += [(leaves[j], leaves[j + 1], j % 5)
                          for j in range(1, len(leaves) - 1, 2)]
            rest = optimum(graph, roots)
            assert optimum(graph) == rest
            for val in (1, 2, 19):
                assert optimum(graph + [(*roots, val)]) == rest + val
                tests += 1
    return tests


def test_joint():
    r1, l1, e1, z = tree(0, 1, 2, 1)
    r2, l2, e2, _ = tree(z, 1, 2, 1)
    cnt = 0
    for weights in product((0, 1, 3, 17), repeat=4):
        outer = [(a, b, w) for (a, b), w in zip(product(l1, l2), weights)]
        graph = e1 + e2 + outer
        rest = optimum(graph, r1 + r2)
        for s, t in product((1, 3, 13), repeat=2):
            assert optimum(graph + [(*r1, s), (*r2, t)]) == rest + s + t
            cnt += 1
    return cnt


def shortened():
    tests = 0
    for flags in product((0, 1), repeat=6):
        for q in (1, 2, 3):
            for omit in combinations(range(len(flags)), q):
                kept = sum(x for i, x in enumerate(flags) if i not in omit)
                for m in range(1, 7):
                    if sum(flags) < m:
                        assert kept < m
                    assert sum(flags) - q <= kept <= sum(flags)
                    tests += 1
    return tests


if __name__ == "__main__":
    assert __debug__
    print("One edge with exterior connections:", test_tree())
    print("Two simultaneous centers:", test_joint())
    print("Shortened-test comparisons:", shortened())
    print("Finite checks only. No CLT or density limit tested by enumeration.")
