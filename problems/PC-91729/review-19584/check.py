"""Algebra and scale checks. The probabilistic estimates are analytical."""
from fractions import Fraction as F
from math import log,sqrt
from itertools import product
for n in [1,2,5,15]:
    u=[F((i*i+1)%9,9) for i in range(n)]
    vals=[]
    for order in [u,u[::-1]]:
        prefix=F(1)
        total=F(0)
        for x in order:
            total+=prefix*x
            prefix*=1-x
        assert prefix+total==1
        vals.append(prefix)
    assert vals[0]==vals[1]
print('forward and reverse stopping decompositions agree')
for n in (3,8,100,128):
    # Synthetic positive shell increments and an arbitrary star comparator.
    inc=[F(1,j+2) for j in range(n)]
    star=[F(3,j+7) for j in range(n)]
    B=F(1)
    D=0
    for x,v in zip(inc,star):
        B+=x
        D+=2*(B*x-v)
    assert B*B==1-sum(x*x for x in inc)+D+2*sum(star)
print('integer-shell subtraction exact')
for P,K in product((1,3,12),(1,12,40)):
    D=P+4*K+3
    M=D+2*K+P+3
    assert max(4*K-D,2*K-M,D-M)<-P
print('Fourier amplification exponents checked')
for J in (64,256,1024,4096):
    D=int(J**.25)+1
    w=[1/sqrt(J*(i+1)) for i in range(J)]
    strip=sum(w[i]*sum(w[max(0,i-D):i+D+1]) for i in range(J))
    assert strip<=(2*D+1)*sum(x*x for x in w)+1e-12
    print('J, weighted near strip',J,round(strip,7))
