"""Third centered trace and sector construction for the pinned-front family."""
from fractions import Fraction as F
import itertools
import numpy as np
def terms(s):
    n=len(s)
    w=s+s[:4]
    moves=[(k+1)%n for k in range(n) if w[k:k+3] in ('100','110')]
    return moves,sum(w[k:k+5]=='11011' for k in range(n))
for n in (13,14):
    a=b=0
    for j in range(1<<n):
        moves,V=terms(format(j,'0%db'%n))
        z=32*V-n
        a+=len(moves)*z
        b+=z**3
    assert F(a,32*n*2**n)==F(1,128)
    assert F(b,32**3*n*2**n)==F(633,16384)
    print("L",n,"cumulants per site",F(a,32*n*2**n),F(b,32**3*n*2**n))
for M in (5,9,20):
    lens=[M,3,3,3,2]
    words={k:''.join('1'*i+'0'*(m-i) for i,m in zip(k,lens))
           for k in itertools.product(*(range(1,m)for m in lens))}
    for k,word in words.items():
        moves,v=terms(word)
        assert v==(k[0]==M-1)*(k[1]==2)+(k[1]==2)*(k[2]==2)+(k[2]==2)*(k[3]==2)
        actual={word[:i]+str(1-int(word[i]))+word[i+1:] for i in moves}
        expected={w for j,w in words.items() if sum(abs(x-y)for x,y in zip(k,j))==1}
        assert actual==expected
    print("M",M,"sector states checked",len(words))
for D in (40,80,160):
    A=np.diag(np.ones(D-1),1)
    e,U=np.linalg.eigh(A+A.T)
    # Unique energies, direct infinite-time average of first 3 occupations.
    p=np.sum((U[0]**2)*np.sum(U[:3]**2,axis=0))
    assert p<=6/(D+1)
    print("D",D,"scaled free boundary probability %.6f"%((D+1)*p))
