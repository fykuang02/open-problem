"""Independent six-site diagnostic for the marked-path IMS and spectator map.

Every edge of the complete graph is tested on the full Fock basis at all
positive charges. Modes are all ups followed by all downs. In the basis
Psi_b = sqrt(q) Z_q(b) Phi_b, twice the full hopping matrix must equal
twice the localized hopping on path complements plus the two defect
matrices of (8). All comparisons are integer. The separate spectator
check includes the fermionic permutation sign when changing the fixed
background to single occupancies. Python 3.10+ with no dependencies.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod

N = 6
SITES = tuple(range(N))


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def g(i, j):
    if i is None or j is None:
        return 1
    if i == j:
        return 0
    return 1 + ((19*(i+j) + 23*i*j + (i-j)**2*61 + 4) % 47)


def encode(state):
    return tuple(((state >> i) & 1) + ((state >> (i+N)) & 1) - 1 for i in SITES)


@lru_cache(None)
def z(b):
    """Recursively sum over the partner of the first hole."""
    if -1 not in b:
        return 1
    h = b.index(-1)
    return sum(g(h, d) * z(tuple(0 if i in (h, d) else b[i] for i in SITES))
               for d in SITES if b[d] == 1)


def hop(s, u, v):
    entries = []
    for offset in (0, N):
        j, k = u + offset, v + offset
        if ((s >> j) ^ (s >> k)) & 1:
            between = (1 << max(j, k)) - (2 << min(j, k))
            entries.append((s ^ (1 << j) ^ (1 << k), (-1)**((s & between).bit_count())))
    return entries


@lru_cache(None)
def extend(s, blocked):
    """Group the free modes first, replace the spectator, then ungroup."""
    modes = tuple(i + N*p for p in (0, 1) for i in blocked)
    t = s
    for i in blocked:
        t |= (1 << i)
        t &= ~(1 << (i+N))

    def swaps(state):
        return sum(((state >> i) & 1) * ((state >> j) & 1)
                   for i in modes for j in range(i+1, N*2) if j not in modes)

    return t, (-1)**(swaps(s) + swaps(t))


def lift(s, t, u, v, k, blocked):
    js, ss = extend(s, blocked)
    jt, st = extend(t, blocked)
    require((jt, k*ss*st) in hop(js, u, v), "spectator sign")
    require(js.bit_count() == N+1 and jt.bit_count() == N+1, "charge one")
    return int(ss*st < 0)


def main():
    vectors = defaultdict(list)
    for s in range(1 << (2*N)):
        if s.bit_count() > N:
            vectors[encode(s)].append(s)
    norm, rhs, lhs = Counter(), Counter(), Counter()
    nlift = neg = nc = np = 0

    # Original kinetic matrix in the Phi variables, multiplied by two.
    for b, states in vectors.items():
        for s in states:
            for u, v in combinations(SITES, 2):
                for t, k in hop(s, u, v):
                    lhs[t, s] += 2 * sum(b) * z(encode(t)) * z(b) * k

    # Sum over fixed backgrounds of any nonnegative charge and every marked path.
    for c in product((-1, 0, 1), repeat=N):
        if sum(c) < 0:
            continue
        blocked = tuple(i for i in SITES if c[i])
        free = tuple(i for i in SITES if not c[i])
        if not free:
            continue
        nc += 1
        Z = z(c)
        for d in range(1, len(free)+1, 2):
            for p in permutations(free, d):
                np += 1
                b = list(c)
                for i, s in enumerate(p):
                    b[s] = (-1)**i
                b = tuple(b)
                w = prod(g(u, v) for u, v in zip(p, p[1:]))
                for s in vectors[b]:
                    norm[s] += w*Z*Z

                    # Localized energy on the full complement, c allowed to change.
                    for u, v in combinations((i for i in SITES if i not in p), 2):
                        for t, k in hop(s, u, v):
                            cp = tuple(0 if i in p else a for i, a in enumerate(encode(t)))
                            rhs[t, s] += 2*w*Z*z(cp)*k

                    # Marked-path movement.
                    for m, u in enumerate(p):
                        for v in free:
                            if v in p:
                                continue
                            l = None if m == 0 else p[m-1]
                            r = None if m+1 == d else p[m+1]
                            require(w % g(l, u) == w % g(u, r) == 0, "move division")
                            weight = w//g(l, u)*g(l, v) + w//g(u, r)*g(v, r)
                            for t, k in hop(s, u, v):
                                neg += lift(s, t, u, v, k, blocked)
                                nlift += 1
                                rhs[t, s] += Z*Z*weight*k

                    # Pair deletion and its adjoint.
                    for u, v in zip(p, p[1:]):
                        require(w % g(u, v) == 0, "deletion division")
                        for t, k in hop(s, u, v):
                            neg += lift(s, t, u, v, k, blocked)
                            nlift += 1
                            rhs[t, s] += Z*Z*(w//g(u, v))*k
                            rhs[s, t] += Z*Z*(w//g(u, v))*k

    require(len(norm) == sum(map(len, vectors.values())), "coverage")
    require(all(norm[s] == sum(b)*z(b)**2 for b, states in vectors.items() for s in states), "norm")
    require(lhs == rhs, "kinetic matrix")
    require(neg > 0, "spectator sign coverage")
    print("PASS exact full Fock IMS and spectator isometry")
    print("backgrounds", nc, "paths", np, "basis states", len(norm),
          "nonzero ordered kinetic matrix entries", len(lhs),
          "lifted matrix checks", nlift, "sign corrections", neg)


if __name__ == "__main__":
    main()
