"""Pair-number projection via exact integer coefficients, then energy conversion."""
from math import sqrt, log
from fractions import Fraction as F

def weights(m):
    q=[1]
    for _ in range(m):
        r=[0]*(len(q)+2)
        for j,v in enumerate(q):
            r[j]+=54*v
            r[j+1]+=42*v
            r[j+2]+=4*v
        q=r
    return q

a,c=sqrt(.54),.2
B=.21
gain = 4*B + 15/8 + 10*B*(a+c)**2
H = -.25*log(.25)-.75*log(.75)
assert gain > 4.5502 > 3+2.75*H
print("limiting energy gain %.10f, theta threshold from 4.5502 %.8f"%(gain,1.5502/H))
for L in (4,6,8,10):
    M=L**3//2
    p=M//2
    q1,q2=weights(M-1),weights(M-2)
    Z=weights(M)[p]
    assert F(21*q1[p-1]+4*q1[p-2],Z) == F(1,4)
    internal=4*F(21*q1[p-1],Z)
    diagonal=2*F(54*21*q2[p-1]+(54*4+21*21)*q2[p-2]+21*4*q2[p-3],Z)
    transfer=21*(54*F(q2[p-1],Z)+2*sqrt(54*4)*F(q2[p-2],Z)+4*F(q2[p-3],Z))
    value=internal+5*(diagonal+2*transfer)
    print("L",L,"projected gain %.9f, V times difference %.6f"%(value,L**3*(value-gain)))
    assert abs(value-gain) < 10/L**3
