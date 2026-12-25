"""Exact tests on power polynomials and weight-layer labels."""
from math import comb,prod
from itertools import combinations,product
def partitions(n, maxpart):
    if not n:yield ()
    for k in range(min(n,maxpart),0,-1):
        for tail in partitions(n-k,k):
            yield (k,)+tail
def rows(q):
    levels=[[i for i in range(1<<q) if i.bit_count()==s] for s in range(q+1)]
    mask=(1<<q)-1
    for s in range(1+q//2):
        n=len(levels[s])
        cells=list(product(levels[s],repeat=2))
        if s*2<q:
            reps=cells
        else:
            reps=[(x,y) for x,y in cells if x<(x^mask)]
            n//=2
        yield [set(c)|{(x^mask,y^mask) for x,y in c} for c in combinations(reps,n)]
def spectrum_counts(q):
    return prod(1+comb(q,s)//(2 if 2*s==q else 1) for s in range(1,1+q//2))
for q in range(1,21):
    radix=2**q+1
    parts=list(partitions(q,q))
    assert len({prod(1+radix**i for i in p) for p in parts})==len(parts)
    if q<=3:
        labels=[set.union(*u) for u in product(*rows(q))]
        for T in labels:
            assert all(x.bit_count()==y.bit_count() for x,y in T)
            assert sum(radix**x.bit_count() for x,y in T)==(1+radix)**q
        T=labels[0]
        w={sum(radix**x.bit_count() for x,y in (T&U)) for U in labels}
        assert len(w)==spectrum_counts(q)
        print('q',q,'labels',len(labels),'pair responses at first label',len(w))
    if q in [4,5,6,8,10,20]:
        print('q',q,'permutation pairs',len(parts),'all distinct pair responses',spectrum_counts(q))
for p in [(3,1),(2,2)]:
    print('q=4 cycles',p,'at t=1/3, response',prod(1+2**i for i in p),'/ 81')
