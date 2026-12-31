"""Trace arbitrary local directed wirings for k parallel incoming ports."""
from itertools import permutations
from fractions import Fraction
for k in (0,1,2):
    # Entries k..k+m-1 are return strands. Their exits plug into the
    # corresponding entry. Exits 0..k-1 are external.
    m=6
    possibilities=set()
    for wire in permutations(range(k+m)):
        out=[]
        for i in range(k):
            j=wire[i]
            seen=set()
            while j>=k:
                assert j not in seen
                seen.add(j)
                j=wire[j]
            out.append(j)
        possibilities.add(tuple(out))
    assert possibilities==set(permutations(range(k)))
    print('total ports',2*k,'possible pairings',len(possibilities))
q=Fraction(21,8)
assert 1-2/q==Fraction(5,21)
print('spacing exponent supremum',1-2/q)
