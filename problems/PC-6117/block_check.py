"""Independent finite transfer checks for S2-S6. Standard library."""
from collections import Counter
from itertools import combinations


def subsets(n):
    return [frozenset(a) for r in range(n+1)
            for a in combinations(range(n), r)]


def test(d):
    n = 2*d
    all_sites = frozenset(range(n))
    cuts = subsets(n)

    def ways(sites):
        if not sites:
            yield ()
        else:
            a = min(sites)
            for j in ((a-1) % n, a):
                b = (2*j+1-a) % n
                if b in sites:
                    for w in ways(sites - {a,b}):
                        yield (j,)+w

    empty = frozenset()
    adj = {}
    queue = [empty]
    for x in queue:
        adj[x] = []
        for y in cuts:
            if x & y:
                continue
            for w in ways(all_sites-x-y):
                adj[x].append((y,w))
                if y not in queue:
                    queue.append(y)
    reached = {x:{x} for x in queue}
    for r in range(1, 3*n):
        reached = {x:{z for y in reached[x] for z,w in adj[y]} for x in queue}
        if all(len(z)==len(queue) for z in reached.values()):
            break
    else:
        raise AssertionError("primitive power")
    count = 0
    # For each word of length 4, check independence of seam differences.
    # Count occurrences by the q-vector in a transfer recursion.
    for x in queue:
        table = Counter({(x,(0,)*n):1})
        for t in range(4):
            new = Counter()
            for (y, q), number in table.items():
                for z, w in adj[y]:
                    u = tuple(v + ((-1)**(j+t) if j in w else 0)
                              for j, v in enumerate(q))
                    new[z,u] += number
            table = new
        differences = {}
        for (y,q), number in table.items():
            offset = tuple(v-q[0] for v in q)
            assert differences.setdefault(y, offset)==offset
            count += number
    print("width", n, "cuts", len(queue), "positive power", r,
          "four-row words", count)


if __name__ == "__main__":
    assert __debug__
    test(3)
    test(4)
    test(5)
