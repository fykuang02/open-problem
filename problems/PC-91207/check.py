"""Compute the identity on full grids. Use integer arithmetic only."""
from collections import deque
from math import isqrt


def stabilize(heights, adj):
    h = list(heights)
    odometer = [0] * len(h)
    todo = deque(i for i, a in enumerate(h) if a >= 4)
    while todo:
        i = todo.popleft()
        n, h[i] = divmod(h[i], 4)
        odometer[i] += n
        for j in adj[i]:
            if h[j] < 4 <= h[j] + n:
                todo.append(j)
            h[j] += n
    return h, odometer


def triangular(n):
    return n*(n+1)//2


def check(m):
    n = 2*m
    adj = [[a*n+b for a, b in ((x-1,y), (x+1,y), (x,y-1), (x,y+1))
            if 0 <= a < n and 0 <= b < n]
           for x in range(n) for y in range(n)]
    f, a = stabilize([6]*(n*n), adj)
    e, b = stabilize([6-x for x in f], adj)
    w = [x-y for x, y in zip(a, b)]
    assert all(0 <= x <= 3 for x in e)
    assert all(4*w[i]-sum(w[j] for j in nb) == e[i]
               for i, nb in enumerate(adj))
    deg = list(map(len, adj))
    queue = deque(i for i in range(n*n) if e[i] >= deg[i])
    count = 0
    while queue:
        i = queue.popleft()
        count += 1
        for j in adj[i]:
            deg[j] -= 1
            if deg[j] == e[j]:
                queue.append(j)
    assert count == n*n

    def layer(x):
        return max(x-m, m-1-x)

    k = min((max(layer(i//n), layer(i%n)) for i, x in enumerate(e)
             if x != 2), default=m)
    axis = [w[(m+i)*n+m] for i in range(m)] + [0]
    rise = [axis[0]-x-triangular(i) for i, x in enumerate(axis)]
    residual = rise[-1]
    assert residual >= 0
    t = (isqrt(1+8*residual)-1)//2
    t += int(triangular(t) < residual)
    assert k == m-t
    skip = m-(triangular(t)-residual)
    assert skip == m or k < skip < m
    for j in range(m+1):
        assert rise[j] == triangular(max(j-k, 0))-max(j-skip, 0)
    return k, axis[0], skip if skip < m else None


if __name__ == "__main__":
    skipped = 0
    for m in range(1, 33):
        k, w, p = check(m)
        skipped += int(p is not None)
        if m in (1, 2, 3, 5, 9, 17, 27, 32):
            print(f"m={m:2}, k={k:2}, w={w:3}, skipped={p}")
    print(f"All 32 full grids passed, {skipped} with a skipped increment.")
