"""Small exact sectors, charge wave-packet dissipation and a product-law check."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, pi, sin, log
from fractions import Fraction


@lru_cache(None)
def moves(k, m):
    sectors = defaultdict(list)
    for pos in combinations_with_replacement(range(k), m):
        counts = Counter(pos)
        sectors[sum(pos)].append(tuple(counts[i] for i in range(k)))
    return sectors


def window(config, i, k):
    w = config[i:i+k]
    return moves(k, sum(w))[sum(j*x for j, x in enumerate(w))]


def component(k, n):
    d = k-2
    L = d*(n-1)+1
    e = tuple(int(i % d == 0) for i in range(L))
    seen = {e}
    queue = [e]
    for a in queue:
        for i in range(L-k+1):
            for w in window(a, i, k):
                b = a[:i]+w+a[i+k:]
                if b not in seen:
                    seen.add(b)
                    queue.append(b)
    return seen, L


def verify(k, n):
    d = k-2
    seen, L = component(k, n)
    target = d*n*(n-1)//2
    predicted = set()
    for x in combinations_with_replacement(range(L), n):
        if sum(x) != target:
            continue
        total = 0
        for i, j in enumerate(x):
            total += j-d*i
            if total < 0:
                break
        else:
            c = Counter(x)
            predicted.add(tuple(c[i] for i in range(L)))
    assert seen == predicted
    f = [sin(pi*i/(L-1))**4 for i in range(L)]
    def dot(w, i):
        return sum(u*f[i+j] for j, u in enumerate(w))
    h = [dot(a, 0) for a in seen]
    avg = sum(h)/len(h)
    var = sum((x-avg)**2 for x in h)/len(h)
    dirichlet = gradient = 0.
    for a in seen:
        for i in range(L-k+1):
            local = [dot(w, i) for w in window(a, i, k)]
            mean = sum(local)/len(local)
            dirichlet += sum((v-mean)**2 for v in local)/len(local)
            gradient += sum((v-dot(a[i:i+k], i))**2 for v in local)/(2*len(local))
    assert abs(dirichlet-gradient) < 1e-9 * max(1., dirichlet)
    prob = len(seen) * Fraction(d, d+1)**L * Fraction(1, d+1)**n
    print(f"k={k} N={n:2d} L={L:2d} |sector|={len(seen):5d} "
          f"entropy={-log(prob):.5f} E/Var={dirichlet/len(seen)/var:.7f}")


def check_three():
    # Integrate conditional variances for w=(0,1/2,2) by total population.
    answer = Fraction()
    for m in range(41):
        for orbit in moves(3, m).values():
            t = [b+4*c for a,b,c in orbit]
            K = len(t)-1
            assert sorted(t) == [min(t)+2*j for j in range(K+1)]
            v = Fraction(len(t)*sum(x*x for x in t)-sum(t)**2, 4*len(t)**2)
            assert v == Fraction(K*(K+2), 12)
            answer += v*len(t)*Fraction(1, 2**(3+m))
    assert 0 < Fraction(2, 9)-answer < Fraction(1, 10**7)
    print("k=3 partial sum through mass 40", f"{float(answer):.10f}", "limit 2/9")


for k, n in [(3,6),(3,8),(3,10),(4,5),(4,7),(5,5),(6,5)]:
    verify(k, n)
check_three()
