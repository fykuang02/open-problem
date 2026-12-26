"""Rational certificate and exhaustive tests of the signed-star inequality."""
from fractions import Fraction as F
from math import isqrt,factorial
import numpy as np
from itertools import product

def upper_exp(x):
    return (sum(x**i/factorial(i) for i in range(14))
            +x**14/factorial(14)/(1-x/15))

def upper_w(k,a):
    if k is None:
        return (upper_exp(2*a)-1)/2
    value=1+2*a/k+(2*a/k)**2/6/(1-2*a/(15*k))
    return (value**k-1)/2

def root_up(x):
    y=10**8
    return F(isqrt(x.numerator*y*y//x.denominator)+1,y)

def margin(l,r,lo,hi):
    if l<3 or lo==0:
        return 1-upper_w(r,hi)
    m=1-F(2,l)
    u=lo*(1+lo/l)**(l-1)
    frac=hi*root_up(F(l-1,3*(l-2)))
    assert frac<1
    saving=u*(1-frac)**2/(1+2/m**2+1/(m*lo))
    return 1-upper_w(r,hi)+saving

blocks=[(1,2),(3,4),(5,6),(7,9),(10,13),(14,18),(19,25),(26,35),
        (36,50),(51,75),(76,115),(116,180),(181,300),(301,550),(551,None)]
assert blocks[0][0]==1 and blocks[-1][1] is None
assert all(a[1]+1==b[0] for a,b in zip(blocks,blocks[1:]))
cut=[0,540,550,560,566,570,574,576,578,579,580]
margins=[]
for l,r in blocks:
    gap=min(margin(l,r,F(i,1000),F(j,1000)) for i,j in zip(cut,cut[1:]))
    margins.append(gap)
    print(f"{l:4d} to {str(r or 'infinity'):8s}  certified floor {(gap*10**6).__floor__():6d} / 1000000")
assert min(margins)>F(1,1000)

# Independently evaluate the numerator and denominator on all stars, in
# nonsymmetric random surroundings and in nearly locked surroundings.
rng=np.random.default_rng(482)
tests=0
for k in range(3,9):
    x=np.array(list(product([-1.,1.],repeat=k)))
    a=1-2/k
    for scale in (1.,4.,18.):
        wt=np.exp(scale*rng.normal(size=len(x)))
        wt/=sum(wt)
        C=x.T@(x*wt[:,None])/k
        T=np.sum((x@C)*x,axis=1)
        for beta in (.1,.35,.7):
            h=beta*x@x.T
            den=np.cosh(h)@wt
            for y in (x[:,0],np.prod(x[:,:3],axis=1),np.sign(rng.normal(size=len(x)))):
                num=np.sinh(h)@(wt*y)
                t=x.T@num/len(x)
                s=np.linalg.solve(a*np.eye(k)+2*C,t)
                g=T*(x@s)
                assert np.linalg.norm(x.T@g/len(x)-t)<1.e-9
                L=x@t
                cubic=0.
                from itertools import combinations
                for A in combinations(range(k),3):
                    cubic+=np.mean(num*np.prod(x[:,A],axis=1))**2
                loss=np.mean(num**2-(num/den)**2)
                target=max(0,np.linalg.norm(t)-np.sqrt(2*cubic)/a)**2/(1+2/a**2+1/(a*k*beta**2))
                assert loss+1.e-9>=target
                tests+=1
print("Signed-star tests",tests)
