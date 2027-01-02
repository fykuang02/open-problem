import numpy as np
from math import factorial,exp
def ring(m,b=1):
    v=np.array([sum((b/2)**(j+2*i)/(factorial(i)*factorial(j+i)) for i in range(28)) for j in range(2*m+2)])
    v/=v[0]
    x=np.arange(m+1)
    gram=(v[abs(x[:,None]-x)]+v[x[:,None]+x+1])/2
    h=np.zeros((m+1,m))
    for j in range(m):
        k=j+.5
        h[j,j]=.5+2*k*k
        h[max(0,j-1),j]-=b*k
        h[j+1,j]=b*k
    l=np.linalg.cholesky(gram[:-1,:-1])
    z=np.linalg.inv(l.T)
    a=z.T@gram[:-1,:]@h@z
    assert np.allclose(a,a.T)
    rates,u=np.linalg.eigh(a)
    p=z@u
    f=np.eye(m)[:,0]/np.sqrt(gram[0,0])
    w=p.T@gram[:-1,:-1]@f
    r=(h@p-np.pad(p*rates,((0,1),(0,0))))*w
    assert np.allclose(gram[:-1,:]@r,0)
    err=2*np.sum((r.T@gram@r)/(rates[:,None]+rates))
    curve=lambda t: (w*w)@np.exp(-rates*t)
    lo,hi=0,3
    for _ in range(48):
        md=(lo+hi)/2
        if curve(md)>1/np.e:
            lo=md
        else: hi=md
    return curve,err,hi
for m in range(1,9):
    c,e,t=ring(m)
    print(m,e,t,c(1),c(2))
c,e,t=ring(5)
d,f,s=ring(8)
assert c(1.50134)-e>1/np.e>c(1.50135)+e
assert max(abs(c(x)-d(x)) for x in np.linspace(0,12,121))<=e+f
from fractions import Fraction as Q
from math import prod
for p in (1,3,7):
    x=[Q(1,1000)]+[Q(100**i) for i in range(p+1)]
    w=[1/prod(y-z for z in x if z!=y) for y in x]
    assert all(sum(a*b**j for a,b in zip(w,x))==0 for j in range(p+1))
    w0=abs(w[0])/sum(a for a in w if a>0)
    assert w0>Q(9,10)
    print('order, lowest-rate share',p,float(w0))
