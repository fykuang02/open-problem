"""Support parities, short-time coefficient and shell-tail constants."""
from itertools import combinations
from math import comb,factorial
from fractions import Fraction as F
for N in (4,6,8,10):
    e=list(combinations(range(N),2))
    patterns=[sum(1<<i for i in I) for I in e]
    p=F(2*(N-2),comb(N,2))
    for x in patterns:
        assert F(sum((x&y).bit_count()%2 for y in patterns),len(patterns))==p
    # Average the diagonal double-commutator terms over the two probes.
    d=comb(N,2)**2
    z=F(4,N**3)*p*p
    mean=d*z
    var=2*d*z*z
    assert var==(2*mean)**2/(2*d)
    assert (2**N)*factorial(2*N)//(2**N*factorial(N))*F(d,N**3)**N<=N**(2*N)
    print('N',N,'time-square coefficient mean',mean,'variance',var)
for n in (4,8,16,32):
    # E||bond|| <= N at J=1, E sum of boundary norms <=2N.
    for t in (1,2,4):
        r=32*n*t
        assert 2*F(4*n*t)**r/factorial(r)<=2*F(1,2)**r
print('factorial tail bound checks passed')
