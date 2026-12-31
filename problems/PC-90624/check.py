from cmath import exp,pi
from random import Random
rng=Random(73)
for L in (12,24,48,96):
    w=[exp(2j*pi*x/L) for x in range(L)]
    A=sum(z*(1 if x<L//2 else -1) for x,z in enumerate(w))/L
    assert abs(A-2j/pi)<3/L
    J=[rng.uniform(-1,1) for _ in w]
    div=sum(w[x]*(J[x-1]-J[x]) for x in range(L))
    assert abs(div-(w[1]-1)*sum(z*j for z,j in zip(w,J)))<1e-12
    for b in (1,2,4):
        K=[sum(J[(x+y)%L] for y in range(b))/b for x in range(L)]
        assert abs(sum(z*j for z,j in zip(w,K))/L)**2<=sum(k*k for k in K)/L+1e-13
    print(L,round(A.real,6),round(A.imag,6))
