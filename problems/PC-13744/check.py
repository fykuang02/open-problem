"""Exact tests of winding, collision and periodic empirical discrepancy."""
from fractions import Fraction as Q
from random import Random
from math import floor
rng=Random(13744)
def psi(r):
    n=floor(r/C)
    return Q(n) if r==n*C else n+Q(1,2)
def rod(y,i):
    return y[i]+D*sum(psi(y[i]-v) for v in y)/N
def A(y):
    return sum(psi(y-v) for v in positions)/N
def A_uniform(y):
    return y/C-Q(1,2)
def check_discrepancy():
    z=sorted(v%C for v in positions)
    cdf=max(max(abs(Q(i,N)-u/C),abs(Q(i+1,N)-u/C)) for i,u in enumerate(z))
    drift=abs(sum(positions)/N-C/2)/C
    for t in z:
        l=sum(Q(floor((t-v)/C))+Q(1,2)-int((t-v)%C==0) for v in positions)/N
        r=sum(Q(floor((t-v)/C))+Q(1,2) for v in positions)/N
        assert max(abs(l-A_uniform(t)),abs(r-A_uniform(t)))<=drift+2*cdf
        assert A(t)==(l+r)/2
for N in (3,5,9,18):
    k=3
    D=Q(6,5)
    C=k-D
    delta=D/N
    for _ in range(30):
        z=sorted(C*Q(v,10007) for v in rng.sample(range(1,10007),N))
        wraps=[rng.randint(-8,8) for j in range(N)]
        positions=[v+n*C for n,v in zip(wraps,z)]
        for i in range(N):
            assert rod(positions,i)==z[i]+delta*(i-Q(N-1,2))+wraps[i]*k-delta*sum(wraps)
        check_discrepancy()
    for wind in (-5,-1,0,2,7):
        h=Q(1,10000)
        mid=C/4
        fixed=[C/2+C*Q(i,2*N) for i in range(N-2)]
        before=[mid+wind*C-h,mid+h]+fixed
        after=[mid+wind*C+h,mid-h]+fixed
        x0=rod(before,0)-wind*k+h
        x1=rod(before,1)-h
        assert x1-x0==delta
        assert rod(after,0)-wind*k-h==x1
        assert rod(after,1)+h==x0
        assert all(rod(before,i)==rod(after,i) for i in range(2,N))
    print("N",N,"30 lifted configurations and 5 contact windings passed")
print("All calculations used exact rational arithmetic.")
