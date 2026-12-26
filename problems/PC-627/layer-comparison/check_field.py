"""Exact check of Regularity (2) and the integrated field correction."""
from itertools import combinations, product
from fractions import Fraction
from functools import cache
from math import prod

SITES = range(5)
edges = [(0,1,5,4),(1,2,7,5),(2,3,6,5),(0,3,9,8),(0,2,3,2),(1,4,4,3)]
fields = [(1,1),(11,10),(5,4),(1,1),(8,5)]


def check(test, *items):
    if not test:
        raise ArithmeticError(items)


def measure(h):
    configs = []
    for s in product((-1,1),repeat=5):
        # exp(K)=p/q, exp(h)=r/s. Constant normalization cancels.
        w = prod((p if s[a]==s[b] else q)**2 for a,b,p,q in edges)
        w *= prod((p if x==1 else q)**2 for x,(p,q) in zip(s,h))
        configs.append((s,w))
    norm = sum(w for _,w in configs)
    @cache
    def moment(*seq):
        return Fraction(sum(w*prod(s[i] for i in seq) for s,w in configs),norm)
    return moment


def main():
    zero = measure([(1,1)]*5)
    count = repeated = 0
    for h in (fields, [(1,1)]*5, [(6,5)]*5):
        G = measure(h)
        def C(a,b):
            return G(a,b)-G(a)*G(b)
        for x,y in product(SITES,repeat=2):
            check(0<=G(x,y)-zero(x,y)<=G(x)*G(y),'field correction')
            for a,b in combinations(SITES,2):
                left = G(x,y,a,b)-G(x,y)*G(a,b)
                right = sum(C(x,u)*G(y,v)+G(x,u)*C(y,v) for u,v in [(a,b),(b,a)])
                check(0<=left<=right,'mixed bound',x,y,a,b)
                count += 1
                repeated += len({x,y,a,b})<4
    print('PASS mixed covariance bounds',count,'with repeated labels',repeated)
    print('PASS integrated field corrections',3*len(SITES)**2)


if __name__=='__main__':
    main()
