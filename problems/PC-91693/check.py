"""PC-91693. Run python check.py with assertions enabled. No dependencies."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


def graph(word):
    """Literal card definition with every intermediate and odd boundary time."""
    h = [0]
    for step in word:
        h.append(h[-1]+step)
    m = len(word)
    even = range(0, m, 2)
    left = {i for i in even if all(h[i] < y for y in h[:i])}
    right = {i for i in even if all(h[i] < y for y in h[i+1:])}
    edges = {(i, j) for i in even for j in even
             if i < j and h[i] == h[j] and min(h[i+1:j]) > h[i]}
    return left, right, edges


def match(word):
    stack, defects, pairs = [], [], []
    for i, bit in enumerate(word, 1):
        if bit == 1:
            stack.append(i)
        elif stack:
            pairs.append((stack.pop(), i))
        else:
            defects.append(i)
    return tuple(pairs), defects + stack, len(defects)


def crossing(first, second):
    seen = first[0].copy()
    while True:
        count = len(seen)
        for i, j in first[2] | second[2]:
            if i in seen or j in seen:
                seen.update((i, j))
        if count == len(seen):
            return int(bool(seen & second[1]))


def q(d):
    return Q(comb(2*d, d), 4**d)


def verify(m):
    groups = {}
    for word in product((-1, 1), repeat=m):
        pairs, defects, s = match(word)
        l, r, e = graph(word)
        assert l == {0} | {i for i in defects[:s] if not i % 2}
        assert r == {i-1 for i in defects[s:] if i % 2}
        assert e == {(i-1, j) for i, j in pairs if i % 2}
        groups.setdefault(pairs, {})[s] = ((l, r, e), defects, sum(word))
    total = success = first = second = 0
    for U, V in product(groups.values(), repeat=2):
        X, Y = U[0][1], V[0][1]
        K, L = len(X)+1, len(Y)+1
        assert set(U) == set(range(K)) and set(V) == set(range(L))
        cov = 0
        counts = [0]*K
        sums = [0]*L
        for s, t in product(range(K), range(L)):
            result = crossing(U[s][0], V[t][0])
            counts[s] += result
            sums[t] += result
            cov += result * (V[t][2]-U[s][2])
            z = 0
            for i in set(X) & set(Y):
                j, h = X.index(i)+1, Y.index(i)+1
                if s >= j and t < h:
                    z += i % 2
                    assert result == 1
                if s < j and t >= h:
                    assert result == 0
            first += z
            second += z*z
        assert cov == sum(a*(L-a) for a in counts) + sum(b*(K-b) for b in sums)
        total += cov
        success += sum(counts)
    assert 2*success == 4**m
    assert Q(first, 4**m) == Q(1, 4)
    assert Q(second, 4**m) == Q(1, 4)+sum(q(i)**2/8 for i in range(1, (m+1)//2))
    assert total > 0
    if m <= 3:
        assert Q(total, 4**m) == {1: Q(1, 2), 3: Q(3, 4)}[m]
    print("m", m, "walk pairs", 4**m, "sqrt(m)*a_n", Q(total, 4**m))


def mass(power):
    # Integral of x^power exp(-x^2/2) over [3/5,3]. Odd Taylor truncation.
    return sum(Q((-1)**j, 2**j*factorial(j))
               * (3**d-Q(3, 5)**d)/d
               for j in range(32) for d in [2*j+power+1])


if __name__ == "__main__":
    assert __debug__
    for m in (1, 3, 5, 7, 9):
        verify(m)
    assert mass(1) > Q(82, 100)
    assert Q(797, 1000)**2 < Q(2, 1)/Q(22, 7)
    assert Q(797, 1000)*mass(2) > Q(91, 100)
    mu = (Q(82, 100)*Q(91, 100))**2/6
    constant = 8*Q(314, 100)*mu**2*Q(3, 5)*Q(122, 100)*Q(45, 46**2)
    assert constant > Q(1, 300)
    print("certified lower constant", constant, float(constant))
