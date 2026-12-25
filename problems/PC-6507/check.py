"""Independent Hurwitz-zeta sum for all image cells, and finite divisor checks."""
import numpy as np
from scipy.special import zeta
def coeff(d,m,n):
    c=d**(-m)
    k=d
    for p in range(2,d+1):
        if k%p==0:
            c*=1-p**(m-n)
            while k%p==0:k//=p
        if k==1:break
    return c
def riesz(g,s):
    g=np.array(g)
    N=len(g); P=g.sum()
    # For every launch site sum separately over the first N right neighbors.
    tail=np.zeros(N)
    for j in range(1,N+1):
        tail+=np.roll(g,j)
        yield zeta(s,tail/P).mean()*P**(-s)
def energy(g,m,n):
    return (m*sum(riesz(g,n))-n*sum(riesz(g,m)))/(n-m)
rng=np.random.default_rng(6507)
for m,n in [(6.,12.),(1.65,2.3),(2.,3.5)]:
    Zm=float(zeta(m,1.)); Zn=float(zeta(n,1.))
    a=(Zn/Zm)**(1/(n-m))
    def eq(A):
        return (m*Zn*A**(-n)-n*Zm*A**(-m))/(n-m)
    cs=[0]+[coeff(i,m,n) for i in range(1,121)]
    assert min(cs[1:])>0
    for q in range(1,121):
        r=sum(cs[d]*(q//d)**(-n) for d in range(1,q+1) if q%d==0)
        assert abs(r*q**m-1)<2e-12
    print('m %.2f n %.2f  spacing %.8f  plateau %.8f'%(m,n,a,eq(a)))
    for A in [.8*a,a,1.5*a]:
        for K in [2,3,5,7,12]:
            g=rng.uniform(.7,1.3,K)
            g*=A/g.mean()
            assert energy(g,m,n)>eq(min(A,a))
            assert abs(energy(np.full(K,A),m,n)-eq(A))<1e-8
    for K in [2,8,32,128,512]:
        gap=energy([a]*(K-1)+[a*(1+K/2)],m,n)-eq(a)
        assert gap>0
        print('K %3d dilute excess %.8g'%(K,gap))
