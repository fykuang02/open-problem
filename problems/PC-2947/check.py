"""Replica-label counts, heat factors and multiscale inequalities."""
from itertools import combinations, permutations, product
from math import erf, exp, pi, sqrt


def check_blocks():
    # An ordinary finite hierarchy before replica continuation.
    # The external replica is 0. There are two summed vertices on a fish.
    sizes = (8, 4, 2, 1)
    for levels in product(range(len(sizes)), repeat=6):
        a,b = min(sizes[i] for i in levels[:2]), min(sizes[i] for i in levels[2:4])
        c = min(sizes[i] for i in levels[4:])
        count = sum(i < a and j < b and i//c == j//c for i,j in product(range(8), repeat=2))
        # Kruskal at positive integer sizes, then continuation in depth order
        assert count == min(a*b,b*c,a*c)
        continued = [1/sizes[j] for j in levels]
        candidate = [continued[i]*continued[j] for i,j in combinations(range(6),2)
                     if i//2 != j//2]
        assert max(candidate) == 1/count
    print('fish hierarchy assignments verified for 4096 edge patterns')


def check_heat():
    # lambda(z)=min(z,1/2)^2. Compare first-jump probabilities
    # on successively finer grids to the explicitly integrated diagonal.
    for t in (1., 16., 256., 4096.):
        expected = exp(-t/4)+sqrt(pi*t)*erf(sqrt(t)/2)
        errors = []
        for R in (128, 1024, 8192, 65536):
            d, probability = exp(-t/4), exp(-t/4)
            for i in range(1,R+1):
                z = i/(2*R)
                p = exp(-t*((i-1)/(2*R))**2) - exp(-t*z*z)
                d += p/z
                probability += p
            assert abs(probability-1) < 1.e-12
            errors.append(abs(d/expected-1))
        assert errors[-1] < .003 and all(i>j for i,j in zip(errors,errors[1:]))
        print(f't={t:4.0f} D/sqrt(t)={expected/sqrt(t):.8f} last relative error < 0.003')


def rank(v, edges):
    parts = list(range(v+1))
    for a,b in edges:
        x,y = parts[a],parts[b]
        if x != y:
            parts = [x if k==y else k for k in parts]
    return v+1-len(set(parts))


def graphs(v):
    pairs = list(combinations(range(1,v+1),2))
    for mult in product(range(3),repeat=len(pairs)):
        weights = dict(zip(pairs,mult))
        if any(tuple(weights[tuple(sorted((p[i-1],p[j-1])))] for i,j in pairs) < mult
               for p in permutations(range(1,v+1))):
            continue
        inner = [pair for pair,m in weights.items() for j in range(m)]
        if rank(v,inner) != v-1:
            continue
        if any(sum(i in e for e in inner)>4 for i in range(1,v+1)):
            continue
        if any(sum(a in S and b in S for a,b in inner)>2*len(S)-2
               for m in range(1,v+1) for S in combinations(range(1,v+1),m)):
            continue
        outer = [(0,i) for i in range(1,v+1) for _ in range(4-sum(i in e for e in inner))]
        yield inner, outer


def verify(v,inner,outer):
    # Evaluate all long-edge sets for a single dyadic threshold.
    # No assumption about the maximizing set enters the enumeration.
    edges = inner+outer
    size = 1 << len(edges)
    ranks = [rank(v,(e for j,e in enumerate(edges) if m >> j & 1)) for m in range(size)]
    imask = (1 << len(inner))-1
    k = len(outer)//2
    best = []
    for d in (7,8,9,13):
        maximum,count = -100000,0
        for F in range(size):
            C = size-1-F
            H = C & imask
            a = 4*F.bit_count()-2*(v-ranks[C])
            soft = a-d*(v+k-C.bit_count()+ranks[C])
            assert 2*soft <= (6-d)*F.bit_count()
            exponent = a+k*(d-4)-d*(v+k-H.bit_count()+ranks[H])
            assert exponent <= 6-d
            if exponent == 6-d:
                assert F == size-1-imask
            if exponent > maximum:
                maximum, count = exponent,1
            elif exponent == maximum:
                count += 1
        best.append((maximum,count))
    if v==1:
        assert best == [(-1,1),(-2,1),(-3,1),(-7,1)]
    if v==2 and k==2:
        assert best == [(-1,1),(-2,1),(-3,1),(-7,1)]
        print('fish maximum and number of maximizers for d=7,8,9,13',best)
    return size


check_blocks()
check_heat()
for v in range(1,5):
    sizes = [verify(v,i,o) for i,o in graphs(v)]
    print(f'v={v} quartic skeletons={len(sizes)} long-edge sets={sum(sizes)}')
