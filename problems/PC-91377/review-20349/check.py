"""Verify toggle classes, binomial polynomials and rooting factors."""
from math import comb

def near(z):
    return {z+u for u in (1,-1,1j,-1j)}

def slots(a):
    return frozenset(x for z in a for x in near(z) if x and
                     x.real%2==x.imag%2==0 and len(a & near(x))==1)

sets = {frozenset([0])}
for n in range(1,8):
    classes = {}
    for a in sets:
        s = slots(a)
        key = (a-s,s)
        classes[key] = classes.get(key,0)+1
    for (core,s), count in classes.items():
        assert count == comb(len(s),n-len(core))
        assert slots(core) == slots(core|s) == s
    assert len(sets) == n*[0,1,2,6,19,63,216,760][n]
    print(n,len(sets),len(classes))
    sets = {a|{x} for a in sets for z in a for x in near(z)-a}
