"""Compare prefix enumeration with a truncated transfer spectrum."""
from functools import lru_cache
from math import comb,pi,sin
def exact(m,d):
    N=2*m
    full=(1<<N)-1
    pred=[(1<<(i-1))|(1<<((i+1)%N)) if i%2 else 0 for i in range(N)]
    @lru_cache(None)
    def count(mask):
        if not mask:
            return 1
        return sum(count(mask^(1<<i)) for i in range(N) if mask>>i&1 and not mask&pred[i])
    norm=one=both=0
    for u in range(1<<N):
        v=full^u
        if any(u>>i&1 and pred[i]&v for i in range(1,N,2)):
            continue
        z=comb(N,u.bit_count())*count(u)*count(v)
        norm+=z
        if v&1:
            one+=z
            if v>>(2*d)&1:
                both+=z
    assert norm==count(full)*2**N
    return one/norm, both/norm-(one/norm)**2
def f(j,k):
    def a(n):
        return -sin(n*pi/2)/(n*pi) if n else .5
    return a(k-j)+a(k+j+1)
assert abs(f(0,1)+1/pi)<1e-15
w=[(2*j+1)**-2 for j in range(160)]
for m in range(4,9):
    norm=sum(x**m for x in w)
    p=sum(f(i,i)*x**m for i,x in enumerate(w))/norm
    for d in range(2,m//2+1):
        e,c=exact(m,d)
        z=sum(f(i,j)**2*x**(m-d)*y**d for i,x in enumerate(w)
              for j,y in enumerate(w))/norm-p*p
        assert abs(p-e)<1e-12 and abs(z-c)<1e-11
        assert c>.5*9**(-d)/pi**2
        print("N=%2d d=%d p=%.9f covariance=%.10f"%(2*m,d,e,c))
print("Prefix counts and 160 transfer modes agree within 1e-11.")
