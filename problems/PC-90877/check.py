# Targeted finite checks, independent of the proof of the comparison estimates.
from fractions import Fraction as Q
from math import pi,cos
from itertools import product
# Truncated Gaussian Fourier coefficients with translations by a Bezout vector.
for harmonics,b in [((2,3),(-1,1)),((6,10,15),(1,1,-1))]:
    assert sum(x*y for x,y in zip(harmonics,b))==1
    K=4**sum(i*i for i in b)
    small,large={},{}
    for v in product(range(-5,6),repeat=len(harmonics)):
        k=sum(i*j for i,j in zip(harmonics,v))
        w=Q(1,2**sum(i*i for i in v))
        for dist,bound in [(small,4),(large,5)]:
            if max(map(abs,v))<=bound:dist[k]=dist.get(k,0)+w
    for k,w in small.items():
        assert w*w<=K*large[k-1]*large[k+1]
    print(harmonics,'inner fibres',len(small),'Bezout K',K)
# Check half-line positivity including odd rings and t>1.
for N in range(5,35):
    for j in range(1,N//2):
        a,b=2*pi*j/N,2*pi*(j+1)/N
        for t in (0.,.1,.85,1.,1.01,1.2,1.6):
            p=sum((cos(i*a)-cos(i*b))*t**i for i in range(N))
            exact=(1-t**N)*t*(1-t*t)*(cos(a)-cos(b))
            exact/=(1-2*t*cos(a)+t*t)*(1-2*t*cos(b)+t*t)
            assert p>=-1e-8 and abs(p-exact)<1e-8*(1+abs(exact))
print('half-line Fourier checks passed, N=5..34')
