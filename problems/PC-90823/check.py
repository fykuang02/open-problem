import numpy as np
from itertools import product
from math import exp, tanh, atanh, acosh, log, cosh, log1p
from scipy.linalg import expm

delta=.1
alpha=acosh(exp(.1))
a=tanh(alpha)
for v in np.linspace(0,.6,61):
    t=tanh(delta*v)
    lam=atanh(t/a)
    g=.1+.5*log1p(-t*t)
    assert g>0
    for x in (-1,0,1):
        assert abs(cosh(alpha*x-lam)-cosh(lam)*exp(g*x*x-delta*v*x))<1.e-13
    assert (log(cosh(lam))+.25*log1p(-t*t))/delta <= .26*v*v+1.e-14
print("local tilt and envelope, 61 values passed")
for L in (4,6):
    N=L*L
    H=np.zeros((N,N))
    for x,y in product(range(L),repeat=2):
        i=x+L*y
        for j,sign,edge in [((x+1)%L+L*y,1,x==L-1),(x+L*((y+1)%L),(-1)**x,y==L-1)]:
            H[i,j]=H[j,i]=-sign*((-1)**(L//2) if edge else 1)
    B=expm(-delta*H)
    rng=np.random.default_rng(101+L)
    fields=rng.choice([-1,1],(10*L,N))
    def logdet(s,mu):
        prod=np.eye(N)
        for f in fields:
            prod=B@(np.exp(delta*mu+s*alpha*f)[:,None]*prod)
        return np.linalg.slogdet(np.eye(N)+prod)
    for mu in (.05,.3,.6):
        sign,x=logdet(-1,mu)
        sign2,y=logdet(1,-mu)
        assert sign==sign2 and abs(x-y-L*mu*N+alpha*fields.sum())<.001
    print("inverse transpose with seams and beta=L passed for L =",L)
