"""Exact free square and restricted-field cumulants at exp(2 beta)=2."""
from fractions import Fraction as Q
from math import factorial, comb
from collections import defaultdict


def coefficients(n, w, K):
    # A factor two per agreeing edge. Track the window spin sum exactly.
    keep = range((n-w)//2, (n+w)//2)
    a = {(0,0):1}
    for i in range(n):
        b = defaultdict(int)
        for x in range(1<<n):
            m = sum(2*((x>>j)&1)-1 for j in keep) if i in keep else 0
            h = n-1-((x^(x>>1))&((1<<(n-1))-1)).bit_count()
            for (y,z),v in a.items():
                e = h + (n-(x^y).bit_count() if i else 0)
                b[x,m+z] += v<<e
        a = b
    Z = sum(a.values())
    M = [Q(sum(v*z**(2*k) for (_,z),v in a.items()),Z) for k in range(K+1)]
    c = [Q(0)]
    for k in range(1,K+1):
        c.append(M[k]-sum(comb(2*k-1,2*j-1)*c[j]*M[k-j] for j in range(1,k)))
    return [(-1)**(k-1)*c[k]/(2*factorial(2*k-1)) for k in range(1,K+1)]


if __name__ == "__main__":
    a,b,c,d = [coefficients(n,w,12) for n,w in [(3,3),(5,3),(7,3),(5,5)]]
    assert all(0<x<=y<=z and y<=u for x,y,z,u in zip(a,b,c,d))
    # Positive error series on an imaginary radius for the two 3x3 laws.
    r = Q(1,20)
    assert c[0]*r*r < Q(1,2)
    for j in range(1,13):
        assert (c[j-1]-b[j-1])*r**(2*j)/j <= sum(
            (z-y)*r**(2*k)/k for k,(z,y) in enumerate(zip(c,b),1))
    print("restricted and total-field power sums ordered through k=12")
    print("3x3 in side 3,5,7 scaled second cumulant powers at k=1,12")
    for values in (a,b,c):
        print(*(f"{float(values[j]):.9g}" for j in [0,11]))
