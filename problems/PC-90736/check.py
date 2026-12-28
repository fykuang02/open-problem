"""Exact algebra tests on a ring. Unnormalized occupation ket = product of creation powers on vacuum."""
from itertools import product
from math import prod

L = 5
weights = (1, -2, 2, 0, -1)


def shift(v, j, q):
    z = list(v)
    z[j] += q
    return tuple(z)


def add(*terms):
    out = {}
    for k, data in terms:
        for n, v in data.items():
            out[n] = out.get(n, 0) + k*v
    return {n: v for n, v in out.items() if v}


def at(data, j, sign):
    if sign > 0:
        return {shift(n, j, 1): v for n, v in data.items()}
    return {shift(n, j, -1): v*n[j] for n, v in data.items() if n[j]}


def mode(data, sign):
    return add(*[(w, at(data, j, sign)) for j, w in enumerate(weights)])


def h(data):
    # H times seven, g=2/7
    return add((7, {n: v*sum(a*(a-1)//2 for a in n) for n, v in data.items()}),
               *[(-2, at(at(data, i, -1), (i+d) % L, 1)) for i in range(L) for d in (-1, 1)])


def twice_dissipator(data, sign):
    def jump(v):
        return mode(v, sign)

    def adj(v):
        return mode(v, -sign)

    return add((2, adj(h(jump(data)))), (-1, adj(jump(h(data)))), (-1, h(adj(jump(data)))))


def falling(a, m):
    return prod(a-i for i in range(m))


def main():
    count = 0
    for n in product(range(6), repeat=L):
        if sum(n) != L:
            continue
        v = {n: 1}
        count += 1
        term = 14*sum(a*b*b for a, b in zip(n, weights)) - 4*sum(weights[i-1]*weights[i] for i in range(L))
        assert add((1, twice_dissipator(v, 1)), (1, twice_dissipator(v, -1))) == {n: 2*term}
        for j in range(L):
            # [7 H, b_j^m] on one basis ket
            prev, cur, moved = None, v, h(v)
            for m in range(1, L+1):
                prev, cur, moved = cur, at(cur, j, -1), at(moved, j, -1)
                reduced = m*n[j] - m*(m+1)//2
                assert add((1, h(cur)), (-1, moved)) == add(
                    (-7*reduced, cur), (2*m, at(prev, j-1, -1)), (2*m, at(prev, (j+1) % L, -1)))
    print("basis states", count, "channel sums", count, "multi-removal identities", count*L*L)
    cases = 0
    for a, b, m in product(range(24), range(24), range(1, 26)):
        assert falling(a, m-1)*b <= falling(a, m) + (m-1)*falling(a, m-1) + falling(b, m)
        cases += 1
    print("factorial comparisons", cases)


if __name__ == "__main__":
    main()
