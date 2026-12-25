"""Independent replay of the 1/180 comparison using graph parity and Walsh transforms.

Run python -B independent.py. Only the Python standard library is used.
All numerical tests are rational.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import prod
from itertools import product


def require(test, message):
    if not test:
        raise ValueError(message)


def steps(site):
    for axis in range(3):
        for sign in (-1, 1):
            yield tuple(v+sign*(axis == j) for j, v in enumerate(site))


def sphere(r):
    return sorted(s for s in product(range(-r, r+1), repeat=3) if sum(map(abs, s)) == r)


x, y, z = (1,0,0), (0,1,0), (-1,0,0)
shell1, shell2, shell3 = set(sphere(1)), sphere(2), sphere(3)
others = sorted(shell1 - {x, y, z})
masks = {v: sum(1 << shell2.index(s) for s in steps(v) if s in shell2)
         for v in shell1.union(shell3)}
require((len(shell1), len(shell2), len(shell3)) == (6,18,38), "shell sizes")
require(sum(mask.bit_count() for mask in masks.values()) == 108, "shell edge count")


def graph_sum(deleted, sources):
    # tanh(Kmin)=1/5. Enumerate edge subsets, weighted by 5^(#unused),
    # summing out odd sites in lexicographic order. Parity at each even
    # site must equal 0 as soon as its last incident group is processed.
    even = set(shell2) - deleted
    odd = sorted(shell1.union(shell3) - deleted)
    require(sources <= set(odd), "source sites")
    index = {v: 1 << j for j, v in enumerate(sorted(even))}
    group = {v: sum(index.get(u, 0) for u in steps(v)) for v in odd}
    closing = {}
    unseen = 0
    for v in reversed(odd):
        closing[v] = group[v] & ~unseen
        unseen |= group[v]
    require(unseen == (1 << len(even))-1, "unvisited even spin")
    states = {0: 1}
    for v in odd:
        all_edges = group[v]
        edge_set = all_edges
        new = defaultdict(int)
        while True:
            if edge_set.bit_count() % 2 == int(v in sources):
                weight = 5**(all_edges ^ edge_set).bit_count()
                for parity, count in states.items():
                    output = parity ^ edge_set
                    if not output & closing[v]:
                        new[output] += weight * count
            if edge_set == 0:
                break
            edge_set = (edge_set-1) & all_edges
        states = new
    require(set(states) == {0}, "unclosed spin")
    return states[0]


def lower(deleted):
    return Q(graph_sum(deleted, {x, y}), graph_sum(deleted, set()))


def moments():
    # Odd sites in the first and third shells are independent given shell 2.
    # Keep five shell 2 spins exposed in the z-deleted graph.
    exposed = [i for i in range(18) if masks[z] >> i & 1]
    require(len(exposed) == 5, "neighbours of z")
    exterior = []
    for s in shell3:
        m = masks[s]
        exterior.append((m, [8**(6-r)*5**r + 8**r*5**(6-r)
                             for r in range(m.bit_count()+1)]))
    project = defaultdict(int)
    for negative in range(1 << len(shell2)):
        w = prod(table[(negative & mask).bit_count()] for mask, table in exterior)
        degree = tuple((negative & masks[s]).bit_count() for s in (x, y, *others, z))
        tail = sum((negative >> k & 1) << i for i, k in enumerate(exposed))
        project[degree, tail] += w
    deltas = [(8**(5-r)*5**r + 8**r*5**(5-r), 8**(5-r)*5**r - 8**r*5**(5-r))
              for r in range(6)]
    A = [0]*64
    B = [0]*1024
    for (degree, tail), w in project.items():
        terms = [w]
        for d in degree[:5]:
            yes, no = deltas[d]
            terms = [v*yes for v in terms]+[v*no for v in terms]
        zsum, zdiff = deltas[degree[5]]
        for i, v in enumerate(terms):
            B[i+32*tail] += v
            A[i] += v*zsum
            A[i+32] += v*zdiff
    # B has five moments and five spin labels, apply Walsh transform to labels.
    for bit in [32, 64, 128, 256, 512]:
        for k in range(1024):
            if k & bit:
                continue
            a, b = B[k], B[k+bit]
            B[k], B[k+bit] = a+b, a-b
    return [[Q(w, row[0]) for w in row] for row in [A, B]]


def pairs(n, upper):
    weight = [Q(1,5)**(i&1) * Q(3,13)**((i >> 1).bit_count()) for i in range(1 << n)]
    for tail in range(0, 1 << n, 4):
        a = tail | (tail.bit_count() & 1)
        b = a ^ 3
        u, v = upper[a], upper[b]
        yield a, b, u, v, weight[a], weight[b]


M = Q(3,5)
D = Q(278,10000)


def estimate(n, upper, g):
    # Affine upper bound to (5+2m)A+(2-m)X, divided by the cosh product.
    ans = Q(0)
    for a, b, u, v, wa, wb in pairs(n, upper):
        wa *= 5+2*M + (2-M)*(5 if a&1 else Q(1,5))
        wb *= 5+2*M + (2-M)*(5 if b&1 else Q(1,5))
        ans += wa*u + wb*v
        if a == 0:                          # pair 1,xy
            require(b == 3 and u == 1, "constant pair")
            ans -= wb * (v-g)
        elif a.bit_count() == b.bit_count() == 2:   # pair xw,yw
            require(a & 1 and b & 2, "two-spin pair")
            # If a', b' are the two actual expectations,
            # v(u-a') + u(v-b') >= uv - a'b' >= uv-g+D.
            ans -= min(wa/v, wb/u)*(u*v-g+D)
    require(ans > 0, "positive affine bound")
    return Q(25,24)*Q(169,160)**(n-1)*ans**2/((1+M)*(5-M))


def floor_str(q):
    return f"{q*10**14//1}/10^14"


def report():
    lo = [Q(6042,10**5), Q(5988,10**5)]
    targets = [Q(4425,10**6), Q(1331,10**6)]
    for j, deleted in enumerate([set(), {z}]):
        val = lower(deleted)
        require(val > lo[j], "lower G")
        print(f"deleted={deleted}, G >= {floor_str(val)}")
    # Check all 4+8 omissions without symmetry reduction.
    for j, deleted in enumerate([set(), {z}]):
        extra = shell1 - {x, y} - deleted
        if deleted:
            extra |= set(steps(z)) - {(0,0,0)}
        require(len(extra) == (4,8)[j], "additional omissions")
        for v in sorted(extra):
            val = lower(deleted | {v})
            print(f"pins={j+1}, extra omission {v}, G >= {floor_str(val)}")
            require(val > Q(572,10000), "lower G with extra omission")
    upper = moments()
    # Five bond fields, omitting x. Even expansion of the cosh.
    A5sq = Q(169,160)**5 * sum(upper[0][i]*Q(3,13)**i.bit_count()
                                  for i in range(0,64,2) if i.bit_count()%2 == 0)**2
    print(f"five-neighbour square < {floor_str(A5sq+Q(1,10**14))}")
    require(A5sq < Q(2055,1000) and Q(572,10000)/Q(2055,1000) > D, "one-site gap")
    for j, n in enumerate((6, 10)):
        benefit = (n-2)*D*Q(9,160)
        # On the interval, denominator is a positive multiple of a
        # squared affine function. The difference between the numerator
        # and the target times that denominator is concave in g.
        for g in (lo[j], Q(1)):
            R = (g+benefit)/estimate(n,upper[j],g)
            print(f"pins={j+1}, g={g}, R >= {floor_str(R)}")
            require(R > targets[j], "local comparison")
    combined = targets[0] + (1-Q(3,20))*targets[1]
    require(combined > Q(1,180), "directional comparison")
    print(f"PASS {combined} > 1/180")


if __name__ == "__main__":
    report()
