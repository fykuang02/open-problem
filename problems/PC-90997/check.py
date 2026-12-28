"""Check finite-cycle lifting by an independent direct truncation."""
from itertools import combinations
from math import pi,cos,sin,prod,fsum
from cmath import exp,phase
def sinc(x):
    return sin(pi*x)/(pi*x) if x else 1.
def max_purity(N,k):
    best=0
    count=0
    # Pin one pair. Every other pair lives on the remaining path.
    for rest in combinations(range(2,N-1),k-1):
        if any(y==x+1 for x,y in zip(rest,rest[1:])):
            continue
        starts=(0,)+rest
        count+=1
        v=[prod(sin(pi*(j-x)/N)*sin(pi*(j-x-1)/N)
                for x in starts) for j in range(N)]
        assert min(v)>=0 and sum(v)>0
        w=[z/sum(v) for z in v]
        P=fsum(z*z for z in w)
        if P>best:
            best,q=P,w
    return best,q,count
for N,k in [(11,2),(16,3),(21,4),(26,5),(32,6)]:
    P,q,count=max_purity(N,k)
    z=sum(v*v*exp(2j*pi*j/N) for j,v in enumerate(q))
    a=N*phase(z)/(2*pi)
    target=(2*P+abs(z))/3
    # The omitted terms at |l|>R have bounded numerator and fourth-power decay.
    R=200
    actual=fsum(v*v*sinc((j-a)/N+l)**4
                for j,v in enumerate(q) for l in range(-R,R+1))
    assert -1e-13<target-actual<2*P/(3*pi**4*(R-2)**3)+1e-13
    lower=(1-2*P)/cos(pi*k/N)
    upper=(1-2*target)/cos(pi*(k+1)/N)
    assert lower<=upper
    print(N,k,count,"P %.9f E %.9f cell lower %.8f right upper %.8f"%
          (P,P-target,lower,upper))
for d in range(1,30):
    assert 3*sum((d-abs(j))**2 for j in range(-d,d+1))==2*d**3+d
print("All phase, power sum and truncation checks passed.")
