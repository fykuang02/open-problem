"""Small finite checks only."""
from math import exp,log
from itertools import product
from random import Random

rng=Random(17960)
sites=list(product(range(2),repeat=3))
edges=[(i,j,rng.gauss(0,1)) for i,x in enumerate(sites) for j,y in enumerate(sites)
       if i<j and sum(abs(a-b) for a,b in zip(x,y))==1]
B=[(i,rng.gauss(0,1)) for i in range(8) for j in range(3)]
assert len(edges)==12 and len(B)==24
rows=[(sum(g*z[i]*z[j] for i,j,g in edges),sum(g*z[i] for i,g in B),z[B[0][0]])
      for z in product((-1,1),repeat=8)]
def vals(s,d=0.):
    weights=[exp(beta*(u+s*v+d*x)) for u,v,x in rows]
    Z=sum(weights)
    return (-log(Z)/beta,-sum(w*v for w,(_,v,_) in zip(weights,rows))/Z,
            sum(w*x for w,(_,_,x) in zip(weights,rows))/Z)

for beta in (.15,.8):
    N=512
    integ=sum((1 if i in (0,N) else 2 if i%2==0 else 4)*vals(i/N)[1]
              for i in range(N+1))/(3*N)
    f,_,m=vals(1)
    err=abs(integ-(f-vals(0)[0]))
    h=.001
    err2=abs((vals(1,h)[0]-2*f+vals(1,-h)[0])/h**2+beta*(1-m*m))
    assert err<2e-9 and err2<5e-7
    print('beta',beta,'D_L',round(f-vals(0)[0],8),'integral OK, curvature OK')
for L in range(1,26):
    ds=[min(i,L-1-i) for i in range(L)]
    def a(i):return (2*i+1)**2
    def b(i,j):return (i+j+1)*(i*j+3)
    actual=sum(a(i)+a(j)+b(i,j) for i in ds for j in ds)
    mult={i:2-int(2*i==L-1) for i in range((L+1)//2)}
    assert actual==2*L*sum(mult[i]*a(i) for i in mult)+sum(mult[i]*mult[j]*b(i,j) for i in mult for j in mult)
print('face rim and corner counts through side 25 OK')
