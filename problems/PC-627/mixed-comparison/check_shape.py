"""Exact tests for shape.md on finite graphs. Run with python -I -B check_shape.py."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import factorial, prod


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def split_at_cycle(blocks, i):
    """Find two half-edges connected outside their block. Base mates use xor 1."""
    owner = {p: j for j, block in enumerate(blocks) for p in block}
    b = blocks[i]
    p = b[0]
    stack = [p ^ 1]
    seen = set()
    while stack:
        q = stack.pop()
        j = owner[q]
        if j == i:
            if q != p:
                return p, q
        elif j not in seen:
            seen.add(j)
            stack.extend(v ^ 1 for v in blocks[j])
    raise ArithmeticError("no return to block")


def leaves(blocks):
    for i, block in enumerate(blocks):
        if len(block) == 2:
            continue
        p, q = split_at_cycle(blocks, i)
        rest = tuple(v for v in block if v not in (p, q))
        for m in range(1, len(rest), 2):
            for d in combinations(rest, m):
                left = (p, *d)
                right = (q, *(v for v in rest if v not in d))
                yield from leaves(blocks[:i] + (left, right) + blocks[i+1:])
        return
    yield tuple(sorted(tuple(sorted(pair)) for pair in blocks))


def cycles(n):
    counts = Counter(leaves((tuple(range(2*n)),)))
    for pairs in counts:
        other = {v: u for a, b in pairs for v, u in ((a, b), (b, a))}
        v, seen = 0, set()
        for _ in range(n):
            seen.update((v, other[v]))
            v = other[v] ^ 1
        check(v == 0 and seen == set(range(2*n)), ("cycle", pairs))
    check(sum(counts.values()) <= factorial(2*n-1), "number of leaves")
    check(len(counts) == 2**(n-1)*factorial(n-1), "number of cycles")
    return counts


def partitions(labels):
    """All even first blocks containing the first occurrence. Retain multiplicity."""
    for k in range(1, len(labels), 2):
        for d in combinations(range(1, len(labels)), k):
            yield ((labels[0], *(labels[j] for j in d)),
                   tuple(labels[j] for j in range(1, len(labels)) if j not in d))


# Jets are the value, first derivative and ordinary second derivative under
# a common additive shift of all the nonzero edge couplings.
def add(a, b, sign=1):
    return tuple(x+sign*y for x, y in zip(a, b))


def mul(a, b):
    return (a[0]*b[0], a[0]*b[1] + a[1]*b[0],
            a[0]*b[2] + 2*a[1]*b[1] + a[2]*b[0])


def logder(jet):
    z, first, second = jet
    return first/z, second/z - (first/z)**2


def verify(name, edges, matchings):
    # Four vertices. Edges record the rational value of exp(K).
    sites, full, b = range(4), 15, 0
    sub = {d: tuple(i for i in sites if d >> i & 1) for d in range(full+1)}
    zero = (Q(0),)*3

    @cache
    def spin_sum(d, labels=()):
        if not set(labels).issubset(sub[d]):
            return zero
        result = zero
        for signs in product((-1, 1), repeat=len(sub[d])):
            spin = dict(zip(sub[d], signs))
            w = Q(prod(spin[x] for x in labels), 1 << len(signs))
            score = 0
            for x, y, ratio in edges:
                if x in spin and y in spin:
                    e = spin[x]*spin[y]
                    w *= ratio**e
                    score += e
            result = add(result, (w, w*score, w*score**2))
        return result

    @cache
    def cumulant(d, labels):
        # Ordinary signed cumulant, from moment expansion by the first block.
        if not set(labels).issubset(sub[d]):
            return Q(0)
        z = spin_sum(d)[0]
        result = spin_sum(d, labels)[0]/z
        for block, rest in partitions(labels):
            if rest:
                result -= cumulant(d, block)*spin_sum(d, rest)[0]/z
        return result

    def ursell(d, labels):
        return (-1)**(len(labels)//2-1)*cumulant(d, tuple(sorted(labels)))

    @cache
    def vacuum(d):
        return mul(spin_sum(d), spin_sum(d))

    @cache
    def connected(d, root):
        # Z_D^2 times the susceptibility row, subtracting all proper components.
        row = zero
        for z in sub[d]:
            row = add(row, spin_sum(d, (root, z)))
        out = mul(row, spin_sum(d))
        for c in range(1, d):
            if root in sub[c] and c & d == c:
                out = add(out, mul(connected(c, root), vacuum(d ^ c)), -1)
        check(min(out) >= 0, ("bad component weight", root, d))
        return out

    @cache
    def exponential(h, labels):
        # Derivatives of exp(2(F_V-F_H)) at zero, by the exponential formula.
        if not labels:
            return Q(1)
        value = Q(0)
        for block, rest in partitions(labels):
            loss = ursell(full, block) - ursell(h, block)
            check(loss >= 0, ("negative coefficient", h, block))
            value += 2*loss*exponential(h, rest)
        return value

    s = sum(ursell(full, (b, z)) for z in sites)
    top = max(sum(ursell(full, (x, y)) for y in sites) for x in sites)
    weight = {full ^ c: connected(c, b)[0]*vacuum(full ^ c)[0]/vacuum(full)[0]
              for c in sub if b in sub[c]}
    check(sum(weight.values()) == s, "sink mass")
    cases = 0
    for k in range(1, 4):
        # The orientation matrix is a cyclic permutation, including a
        # missing interaction on the three-edge graph.
        total = lower = Q(0)
        for xs in product(sites, repeat=k):
            pairs = tuple((x, (x+1) % 4) for x in xs)
            labels = sum(pairs, ())
            left = Q(0)
            for z in sites:
                t = (b, z) + labels
                actual = ursell(full, t)
                bound = sum(n * prod(ursell(full, (t[u], t[v])) for u, v in p)
                            for p, n in matchings[k+1].items())
                check(0 <= actual <= bound, ("connected bound", t))
                left += actual
            rhs = sum(w*exponential(h, tuple(sorted(labels))) for h, w in weight.items())
            part = 2**k * sum(w*prod(ursell(full, p) - ursell(h, p) for p in pairs)
                              for h, w in weight.items())
            check(left == rhs and left >= part, ("exponential identity", labels))
            total += left
            lower += part
            cases += 1
        check(0 < lower <= total <= factorial(2*k+1)*s*top**k, ("moments", k))

    # Independently compare (8) against the spin covariance numerator
    # differentiated twice. Work with factorial moments so N/K^2 cancels.
    for a in (1, 2, 3):
        numerator = zero
        for x, y in product(sites, repeat=2):
            numerator = add(numerator, mul(spin_sum(full), spin_sum(full, (a,b,x,y))))
            numerator = add(numerator, mul(spin_sum(full, (a,b)), spin_sum(full, (x,y))), -1)
        first, second = logder(numerator)
        e0, v0 = logder(spin_sum(full))
        mass = score = square = Q(0)
        for cb, ca in product(sub, repeat=2):
            if b not in sub[cb] or a not in sub[ca] or ca & cb:
                continue
            h = full ^ cb ^ ca
            n, n1, n2 = mul(connected(cb, b), connected(ca, a))
            e, v = logder(spin_sum(h))
            delta = e0 - e
            mass += vacuum(h)[0]*n
            score += vacuum(h)[0]*(n1 - 2*delta*n)
            square += vacuum(h)[0]*(n2 - 4*delta*n1 + (4*delta**2 - 2*(v0-v))*n)
        check(2*mass == numerator[0], ("two components", a))
        check(score/mass == first-2*e0, ("log derivative", a))
        check(square/mass - (score/mass)**2 == second-2*v0, ("log curvature", a))
    print(name, "paired derivative tests", cases, "two-root tests", 3)


if __name__ == "__main__":
    match = {n: cycles(n) for n in range(1, 6)}
    print("leaves", [sum(c.values()) for c in match.values()])
    ring = [(x, (x+1) % 4, Q(3, 2)) for x in range(4)]
    verify("ring", ring, match)
    verify("star", [(0, i, Q(i+2, i+1)) for i in (1, 2, 3)], match)
