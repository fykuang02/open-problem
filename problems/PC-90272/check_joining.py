"""Exact finite checks of the two routes to joining, Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod
from functools import lru_cache
from collections import Counter


def require(value):
    if not value:
        raise ArithmeticError("failed joining regression")


def law(bonds, fields):
    # Positive rational aligned/unaligned weight ratios exp(2J).
    return {x: prod(w for i, j, w in bonds if x[i] == x[j]) *
            prod(h for h, z in zip(fields, x) if z > 0)
            for x in product((-1, 1), repeat=len(fields))}


def stats(weights):
    den = sum(weights.values())

    @lru_cache(None)
    def moment(key):
        return Q(sum(w * prod(x[i] for i in key) for x, w in weights.items()), den)

    @lru_cache(None)
    def cumul(key):
        # Separate the block of the first labelled slot.
        ans = moment(key)
        for size in range(1, len(key)):
            for cc in combinations(range(1, len(key)), size-1):
                t = (0,) + cc
                ans -= cumul(tuple(key[i] for i in t)) * moment(
                    tuple(q for i, q in enumerate(key) if i not in t))
        return ans

    return moment, cumul


def binary(weights, S, a, b):
    alpha = Q(2, 7)
    initial = stats(weights)[1]((a, b))
    total = sum(weights.values())
    level = [weights]
    drift = 0
    tested = 0
    for w in S:
        new = []
        for old in level:
            mean, c = stats(old)
            m = mean((w,))
            drift += (Q(sum(old.values()), total)*alpha**2 /
                      (1-alpha**2*m**2)*c((a, w))*c((b, w)))
            for e in (-1, 1):
                after = {x: z*(1+e*alpha*x[w])/2 for x, z in old.items()}
                q = e*alpha/(1+e*alpha*m)
                updated = stats(after)[1]
                for u, v in product(range(4), repeat=2):
                    pred = c((u, v)) + q*c((u, v, w))-q*q*c((u, w))*c((v, w))
                    require(updated((u, v)) == pred >= 0)
                    tested += 1
                new.append(after)
        level = new
    final = sum(Q(sum(q.values()), total)*stats(q)[1]((a, b)) for q in level)
    require(0 < drift == initial-final)
    return tested


def heat(weights, S, a, b, degree):
    # Multivariate Taylor coefficients of the actual tilted law, then
    # the exact Gaussian moments. Does not use the cumulant recursion.
    top = 2*degree
    I = sorted((k for k in product(range(top+1), repeat=len(S))
                if sum(k) <= top), key=sum)
    origin = (0,)*len(S)
    Z, U, V, W = {}, {}, {}, {}
    quotient = {}
    M = sum(weights.values())
    for k in I:
        den = M*prod(factorial(r) for r in k)
        terms = {x: p*prod(x[i]**r for i, r in zip(S, k)) for x, p in weights.items()}
        for arr, js in [(Z, ()), (U, (a,)), (V, (b,)), (W, (a, b))]:
            arr[k] = Q(sum(q*prod(x[i] for i in js) for x, q in terms.items()), den)
        # quotient = U*V/Z, Z(0)=1
        val = 0
        for j in product(*(range(r+1) for r in k)):
            t = tuple(r-i for r, i in zip(k, j))
            val += U[j]*V[t]
            if j != origin:
                val -= Z[j]*quotient[t]
        quotient[k] = val
    taylor = [Q(0)]*(degree+1)
    for k in I:
        if all(r % 2 == 0 for r in k):
            taylor[sum(k)//2] += (W[k]-quotient[k])*prod(
                prod(range(1, r, 2)) for r in k)
    return [factorial(i)*sum(taylor[i-j]*Q(-len(S), 2)**j/factorial(j)
                             for j in range(i+1)) for i in range(degree+1)]


def splits(weights, S, a, b, degree, cross=True):
    # Apply the generator to products by explicit labelled splits.
    c = stats(weights)[1]
    state = Counter({((a, b),): 1})
    values = []
    for step in range(degree+1):
        values.append(sum(coef*prod(c(key) for key in fs)
                          for fs, coef in state.items()))
        if step == degree:
            break
        nxt = Counter()
        for fs, coef in state.items():
            for z in S:
                for i, A in enumerate(fs):
                    rest = fs[:i]+fs[i+1:]
                    # Count unordered bipartitions by fixing the first slot.
                    for mask in range(1, 1 << (len(A)-1)):
                        L = tuple(q for j, q in enumerate(A) if (2*mask >> j) & 1)
                        R = tuple(q for j, q in enumerate(A) if not (2*mask >> j) & 1)
                        key = tuple(sorted(rest + (tuple(sorted(L+(z,))),
                                                   tuple(sorted(R+(z,))))))
                        nxt[key] -= coef
                if cross:
                    for i, j in combinations(range(len(fs)), 2):
                        key = tuple(sorted(tuple(sorted(A+(z,))) if l in (i, j)
                                           else A for l, A in enumerate(fs)))
                        nxt[key] += coef
        state = nxt
    return values


def compare():
    edges = [(0, 1, 2), (1, 2, 4), (2, 3, 3), (3, 0, 5), (1, 3, 2)]
    H = (Q(3, 2), Q(7, 4), Q(9, 5), Q(2))
    upper = stats(law(edges, (1,)*4))[1]
    lower = stats(law(edges, H))[1]
    count = 0
    for signs in product((-1, 0, 1), repeat=4):
        c = stats(law(edges, tuple(h**s for h, s in zip(H, signs))))[1]
        for pair in product(range(4), repeat=2):
            require(0 < lower(pair) <= c(pair) <= upper(pair))
            count += 1
    print("field comparisons", count)
    for fields, S, a, b in [((Q(2), Q(1, 3), Q(7, 4), Q(4, 9)), (0, 1, 2), 0, 2),
                            ((Q(5, 3), Q(4, 7), Q(6, 5), Q(2)), (1, 3), 0, 0),
                            ((1, 1, 1, 1), (1, 2), 0, 3)]:
        w = law(edges, fields)
        n = binary(w, S, a, b)
        exact = heat(w, S, a, b, 4)
        require(exact == splits(w, S, a, b, 4))
        require(exact[1] < 0)
        mutant = splits(w, S, a, b, 4, cross=False)
        require(mutant[:2] == exact[:2] and mutant != exact)
        print("pair", (a, b), "sites", S, "binary updates", n,
              "heat orders 0 to 4, missing cross terms rejected")


if __name__ == "__main__":
    compare()
