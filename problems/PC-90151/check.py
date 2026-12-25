"""Test the strengthened entropy projection on non-product discrete laws."""
from math import log, sqrt
from random import Random
rng=Random(90151)
X=[0.1,1.,3.]
gamma=[.25,.45,.30]
def norm(a):
    return [x/sum(a) for x in a]
def klterm(a,b):
    return a*log(a/b)-a+b
def run():
    p=norm([.1+rng.random() for _ in range(3*2*4)])
    mu=lambda i,s,u:p[8*i+4*s+u]
    m=[sum(p[8*i:8*i+8]) for i in range(3)]
    lam=[sum(p[u::4]) for u in range(4)]
    excess=sum(klterm(p[l],m[l//8]*lam[l%4]/2) for l in range(24))
    signed=projected=0.
    for i,x in enumerate(X):
        for j,y in enumerate(X):
            w=1+sqrt(x)+sqrt(y)
            projected+=w*klterm(m[i]*gamma[j],m[j]*gamma[i])
            for s in range(2):
                for t in range(2):
                    for u in range(4):
                        signed+=w*klterm(mu(i,s,u)*gamma[j]/2,mu(j,t,u)*gamma[i]/2)
    assert signed>=projected+excess-1e-12
    return signed-projected-excess
def g(v):
    return v/sqrt(1+v*v)
for i in range(-70,70):
    for j in range(i,70):
        for u in (.01,.04,.1):
            assert u*(1-u)*(g(j/10)-g(i/10))>=0
print("minimum discrete residual in 256 trials %.8f"%min(run() for _ in range(256)))
print("piston contact signs verified")
