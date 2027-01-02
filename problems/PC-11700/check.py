"""Exact polynomial certificates, followed by synthetic shift inversions."""
from itertools import zip_longest
def mul(*ps):
    z = [1]
    for p in ps:
        w=[0]*(len(z)+len(p)-1)
        for i,a in enumerate(z):
            for j,b in enumerate(p):
                w[i+j]+=a*b
        z=w
    return z

def sub(p,q):
    return [a-b for a,b in zip_longest(p,q,fillvalue=0)]
def diff(p):
    return [i*a for i,a in enumerate(p) if i]
def W(p,q):
    return sub(mul(p,diff(q)),mul(diff(p),q))

def extend(a,n):
    while len(a)<=n:
        a.append(sub(mul([2,1],a[-1]),a[-2]))
    return a
def C(k):
    return extend([[1],[1,1]] if k%2 else [[2],[2,1]],k//2)[k//2]
def S(k):
    return extend([[1],[3,1]],k)[k]

def certify(m,k):
    p=mul(*([C(m)]*k),S(m+1) if k==2 else [1])
    q=mul(*([C(m+2)]*k),S(m) if k==2 else [1])
    a=mul(*([C(m),C(m+1)]*k),S(m+2) if k==2 else [1])
    b=mul(*([C(m+2),C(m+3)]*k),S(m) if k==2 else [1])
    r=W(p,q)
    s=W(a,b)
    j=W(mul(s,q,q),mul(r,b,b))
    for w in (r,s,j):
        assert w[0]>0 and min(w)>=0,(k,m,min(w))
    return p,q,a,b

from math import tanh,exp,cosh

def vector(i,x,kind):
    if kind==0:
        return exp(-2*i*x)
    return tanh(i*x)**kind

def poly(p,u):
    return sum(a*u**i for i,a in enumerate(p))

def det(d,e):
    return d[0]*e[1]-d[1]*e[0]

def trial(m,k,temps,gaps,show=False):
    probs=[g/(2*temps) for g in gaps]
    y=[]
    for j in range(m,m+5):
        a,b=(vector(j,x,k) for x in probs)
        y.append([100+250*a+80*b,700-120*a+400*b])
    d=[[v-u for u,v in zip(left,right)] for left,right in zip(y,y[1:])]
    den=det(d[0],d[1])
    beta=det(d[2],d[1])/den
    alpha=det(d[0],d[2])/den

    # Locate roots numerically by bracketing. Only the signal model
    # is used for the inversion, the actual two gaps are used for validation.
    def residual(g):
        v=[vector(j,g/(2*temps),k) for j in range(m,m+4)]
        return (v[3]-v[2])-alpha*(v[2]-v[1])-beta*(v[1]-v[0])
    roots=[]
    for left in range(3,950,10):
        right=left+10
        if residual(left)*residual(right)<0:
            for _ in range(46):
                mid=(left+right)/2
                if residual(left)*residual(mid)>0:
                    left=mid
                else:
                    right=mid
            roots.append((left+right)/2)
    assert len(roots)==2 and max(abs(a-b) for a,b in zip(roots,gaps))<1e-5,(m,k,roots)

    # Predict the held-out fifth row from the first two differences.
    def direction(g):
        v=[vector(j,g/(2*temps),k) for j in range(m,m+5)]
        return [(b-a)/(v[1]-v[0]) for a,b in zip(v,v[1:])]
    t,u=map(direction,roots)
    slope=(t[3]-u[3])/(t[1]-u[1])
    pred=[slope*v+(t[3]-slope*t[1])*w for v,w in zip(d[1],d[0])]
    assert max(abs(a-b) for a,b in zip(pred,d[3]))<1e-6
    # Bound in ppm of uniform per-entry perturbation ruling out rank one.
    v=sum(abs(a) for a in d[0]+d[1])
    emax=abs(den)/((v*v+8*abs(den))**.5+v)
    if show:
        print("kernel, start, fitted scales (K), rank-one exclusion radius (ppm)",k,m,roots,emax)

for m in range(1,25):
    for k in (1,2):
        p,q,a,b=certify(m,k)
        x=.65/m
        u=2*cosh(2*x)-2
        v=[vector(i,x,k) for i in range(m,m+4)]
        assert abs((v[2]-v[1])/(v[1]-v[0])-poly(p,u)/poly(q,u))<1e-10
        assert abs((v[3]-v[2])/(v[1]-v[0])-poly(a,u)/poly(b,u))<1e-10
print("48 exact derivative-sign certificates passed")
for m in (1,2,3,6,12,24):
    for k in range(3):
        trial(m,k,300*m,[80,450],m==2)
print("18 inversions and held-out tests passed")
