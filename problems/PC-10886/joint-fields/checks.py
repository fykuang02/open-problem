"""Deterministic checks for the mixed-field and pressure arguments.

All assertions are explicit so Python -OO and ordinary Python give the same
results. No output serves as a numerical input to any theorem.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import atanh, comb, factorial, log, cosh, tanh


def check(test, *where):
    if not test:
        raise ArithmeticError(where)


def forest(nodes, cutoff):
    edge = {}
    n = len(nodes)
    for i in range(n):
        d, j = min((abs(nodes[i]-nodes[j]), j) for j in range(n) if i != j)
        if d <= cutoff:
            edge[i] = j
    pairs = {(i, j) for i, j in edge.items() if i < j and edge.get(j) == i}
    reduced = dict(edge)
    for i, j in pairs:
        del reduced[i]
    # After picking one root per mutual pair, reconstruct all positions
    # from the roots and edge differences. A longer cycle would stall here.
    rebuilt = {i: x for i, x in enumerate(nodes) if i not in reduced}
    while len(rebuilt) < n:
        before = len(rebuilt)
        for i, j in reduced.items():
            if j in rebuilt:
                rebuilt[i] = rebuilt[j] + nodes[i]-nodes[j]
        check(len(rebuilt) > before, 'cycle', nodes, cutoff)
    check(all(rebuilt[i] == nodes[i] for i in range(n)))
    return len(edge)-2*len(pairs), len(pairs)


def graphs():
    found = Counter()
    for n in range(2, 7):
        for xs in product(range(4), repeat=n):
            for cut in range(4):
                q, m = forest(xs, cut)
                found[n, q, m] += 1
    nchecks = 0
    for n in range(2, 61):
        for m in range(n//2+1):
            for q in range(n+1-2*m):
                sinks = n-q-2*m
                # Ignore nearest-neighbour restrictions for the upper bound.
                count = comb(n, 2*m)*comb(n-2*m, q)
                count *= factorial(2*m)//(2**m*factorial(m))*n**q
                check(count <= 3**n*n**(q+m))
                check(2*(q+m)+sinks-q == n)
                for e in (F(1), F(5, 4), F(7, 5)):
                    cost = (q+m)+sinks*e/3+q*(e/3-1)+m*(2*e/3-1)
                    check(cost == n*e/3)
                nchecks += 1
    # Resolving distance ties arbitrarily can create a directed triangle.
    xs = [1, 1, 1]
    cycle = [1, 2, 0]
    check(all(xs[i] == xs[j] for i, j in enumerate(cycle)))
    print('forests', sum(found.values()), 'tie/cutoff examples and', nchecks,
          'counting and exponent cases')


def shells():
    # At 2E=3 the squared kernel mass per dyadic shell is L_j^2.
    # L_j=1, j, 1/j, including both summable and nonsummable cases.
    for p in (-1, 0, 1):
        last = None
        mass = F(0)
        for j in range(1, 401):
            value = F(j)**(2*p)
            mass += value
            fraction = value/mass
            check(last is None or fraction < last)
            last = fraction
        check(last < F(1, 100))
    # Negative control. The logarithmic exponent and monotonicity alone
    # allow persistent spikes of the last-shell fraction.
    total = 0
    previous = None
    k = 0
    for n in range(1, 81):
        for b in list(range(1, n+1)) + list(range(n-1, -1, -1)):
            k += 1
            h = F(4**b, 8**k)
            check(previous is None or h < previous)
            previous = h
            total += 4**b
            if b == n:
                check(k == n*n and F(4**b, total) > F(1, 3))
    print('shells 3 borderline sequences and 80 persistent-spike controls')


def finite_ising():
    # Ferromagnetic 2 x 5 ladder. Unit k weighs each agreement by k.
    # Dividing k by a factor is still ferromagnetic for the choices below.
    sites = range(10)
    edges = [(i, j) for i, j in combinations(sites, 2)
             if abs(i//2-j//2)+abs(i%2-j%2) == 1]
    left = (0, 1)
    right = (8, 9)
    gap = tuple(i for i in sites if i not in left+right)
    all_sites = tuple(sites)
    rows = []
    for s in product((-1, 1), repeat=10):
        stars = [sum(s[i]*s[j] for i, j in edges if x == i or x == j)
                 for x in sites]
        total = sum(s[i]*s[j] for i, j in edges)
        check(sum(stars) == 2*total)
        w = 2**((len(edges)+total)//2)
        rows.append((s, stars, w))
    normal = sum(w for _, _, w in rows)
    def moment(A, a, b=0):
        return sum(w*F(21, 20)**(a*sum(e[j] for j in A))
                   * F(6, 5)**(b*sum(s[j] for j in A))
                   for s, e, w in rows)/normal
    for a in [-1, 1]:
        # A decrease by this thermal source preserves ferromagnetism even
        # when both endpoints contribute. A staggered sign reverses GKS.
        check(F(2)*(F(20, 21)**4) > 1)
        check(moment(left+right, a) > moment(left, a)*moment(right, a))
        opposite = sum(w*F(21, 20)**(a*(sum(e[j] for j in left)-sum(e[j] for j in right)))
                       for s, e, w in rows)/normal
        check(opposite < moment(left, a)*moment(right, -a))
        for b in (-1, 0, 1):
            kept = left + right
            check(moment(all_sites, a, b)**2 <= moment(kept, 2*a, 2*b)*moment(gap, 2*a, 2*b))
            check(moment(kept, a, b)**2 <= moment(all_sites, 2*a, 2*b)*moment(gap, -2*a, -2*b))
    # Conditional projections of two separated stars. Each star is
    # measurable inside its own block, with no bond across the two blocks.
    def star_mean(i):
        return F(sum(w*e[i] for _, e, w in rows), normal)
    c0, c8 = star_mean(0), star_mean(8)
    pred = {}
    odds = Counter()
    m1, m2 = Counter(), Counter()
    for s, e, w in rows:
        # Cut the ladder at sites 4 and 5.
        k = s[4:6]
        a, b = e[0]-c0, e[8]-c8
        r = pred.setdefault(k, [0, 0, 0, 0])
        for i, v in enumerate((1, a, b, a*b)):
            r[i] += w*v
        x, y = s[:4], s[6:]
        odds[x, y] += w
        m1[x] += w
        m2[y] += w
    for w, a, b, pair in pred.values():
        check(w*pair == a*b)
    ratios = [F(normal*odds[x, y], m1[x]*m2[y]) for x in m1 for y in m2]
    check(0 < min(ratios) < 1 < max(ratios))
    for a, b in product((-1, 1), repeat=2):
        value = moment(left+right, a, b)/moment(left, a, b)/moment(right, a, b)
        check(min(ratios) <= value <= max(ratios))
    print('ladder', normal, 'partition units,', len(pred),
          'separator identities,', len(ratios), 'density comparisons')


def cusp():
    # Smooth log moments per volume J_V(t)=t^2/2+log(cosh(Vt))/V.
    # The limit has a cusp. Targets strictly inside its subgradient at
    # zero are missed by every derivative at a differentiability point.
    count = 0
    for j in range(-9, 10):
        z = j/10
        for volume in (8, 64, 512, 4096):
            lo, hi = sorted((0., atanh(z)/volume))
            for _ in range(64):
                mid = (lo+hi)/2
                if mid+tanh(volume*mid) < z:
                    lo = mid
                else:
                    hi = mid
            t = (lo+hi)/2
            check(abs(t+tanh(volume*t)-z) < 1.e-14)
            val = t*z-t*t/2-log(cosh(volume*t))/volume
            check(-1.e-14 < val <= log(2)/volume+1.e-14)
            count += 1
    print('finite-box tilts', count, 'nonexposed-target checks')


if __name__ == '__main__':
    graphs()
    shells()
    finite_ising()
    cusp()
