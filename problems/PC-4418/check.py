"""Exact arithmetic in Z[z]/(1+...+z**12), with z a primitive 13th root."""
from fractions import Fraction as F
from itertools import combinations_with_replacement

def red(a):
    return [x-a[12] for x in a]
def mul(a,b):
    p=[0]*13
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            p[(i+j)%13]+=x*y
    return red(p)
def chi(u):
    return (1 if pow(u,6,13)==1 else -1) if u%13 else 0
G=[chi(i) for i in range(13)]
assert mul(G,G)==[13]+[0]*12
O=range(1,13,2)
rows=[]
for a in O:
    row=[]
    for b in O:
        p=[0]*13
        for u in O:
            # 2*(cos((a-b)*u*pi/13)-cos((a+b)*u*pi/13))
            for j in (-1,1):
                p[(j*(a-b)*u//2)%13]+=chi(u)
                p[(j*(a+b)*u//2)%13]-=chi(u)
        v=mul(p,G)
        assert not any(v[1:])
        m=F(3,2)*(a==b)+F(v[0],26)
        assert m.denominator==1
        row.append(int(m))
    rows.append(row)
    print(a,row)
assert rows[0][2]==-1
# Exhaust branches with a 13 in a Virasoro denominator and c in [2,2.19].
def central(m):
    return 1-F(6,m*(m+1))
hits=[]
for m in [12,13]:
    for k,l in combinations_with_replacement(range(3,6),2):
        c=central(m)+central(k)+central(l)
        if 2<=c<=F(219,100):
            hits.append((m,k,l,c))
            print(m,k,l,c)
assert len(hits)==2
assert central(25)+central(3)+central(4)>F(219,100)
assert central(12)+central(3)+central(5)>F(219,100)
