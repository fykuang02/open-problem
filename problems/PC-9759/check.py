"""Independent finite checks for the shifted-density argument."""
from math import pi,log,exp,sqrt,hypot
from itertools import permutations
r,R=8.,87.
cap=2*pi/log(R/r)
for n in [10,100,1000]:
    step=(R-r)/n
    s=sum(2*pi/(r+(i+.5)*step)/log(R/r)**2*step for i in range(n))
    print('quadrature',n,round(s,7))
assert abs(s-cap)<1e-5
for lam in [.02,.13,.24]:
    assert -.5*log(1-lam**2)<=lam**2
p,q,u=[.2,.4,.3,.1],[.1,.2,.1,.6],[.2,.3,.2,.3]
D=lambda x:sum(a*log(a/b) for a,b in zip(x,u))
for x in [(0,1,5,21),(21,1,3,10)]:
    diff=abs(sum((a-b)*c for a,b,c in zip(p,q,x)))
    e=sum((a+b)*c*c for a,b,c in zip(p,q,x))
    assert diff<=sqrt(2*e)*(sqrt(D(p))+sqrt(D(q)))
X=[(1,2),(1.1,1.98),(2,3),(3,3)]
Y=[(1,2),(1.4,1.98),(2,3),(3.5,3)]
def score(a,b):return exp(-25*hypot(a[0]-b[0],a[1]-b[1])**2)
best=max(sum(score(a,b) for a,b in zip(X,y)) for y in permutations(Y))
env=sum(max(score(a,b) for b in Y) for a in X)
assert env>best
print('scores',round(best/4,6),round(env/4,6))
print('disk integral at unit density, width 0.1',pi*.01)
