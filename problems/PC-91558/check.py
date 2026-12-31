"""Exact rational tests for the delayed alphabet cutoff."""
from fractions import Fraction as F
def bracket(x,H):
    a,b,c,d = 0,1,1,1
    while b+d<=H:
        if F(a+c,b+d)<x:
            a,b = a+c,b+d
        else:
            c,d = a+c,b+d
    assert b*c-a*d==1 and F(a,b)<x<F(c,d)
    return b+d

for x in [F(415,1009), F(381,997), F(500,1001)]:
    rec = []
    lo,hi = F(1),F(0)
    for j in range(1,802):
        r = (x*j)%1
        if 0 < r < min(lo,F(1,2)) or max(hi,F(1,2)) < r < 1:
            rec.append(j)
        lo,hi = min(lo,r),max(hi,r)
    for H in range(4,401):
        n = bracket(x,H)
        assert H<n<=2*H and n in rec
        assert min(j for j in rec if j>H) <= n
    print("rotation surrogate",x,"tested H from 4 to 400")
