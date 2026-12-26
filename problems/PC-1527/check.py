"""Certificate checks. The lower bounds use one shared proposal across copies."""
from math import pi,sqrt,tanh,atanh,acos,exp
from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

# Halo autocorrelation. Integrate area overlap over positions of the birth.
overlap=lambda r:(2*acos(r/2)-r*sqrt(4-r*r)/2)/pi
b=1-3*sqrt(3)/(4*pi)
assert abs(quad(lambda r:2*r*overlap(r),0,1)[0]-b)<1.e-12
# Exhaust adversarial deletions at a point of the torus.
def cost(k,l):
    return k+l-int((k>0)!=(l>0))
for k,l in product(range(8),repeat=2):
    for common in range(min(k,l)+1):
        c=cost(k,l)
        drop=0
        if common:
            drop+=common*(c-cost(k-1,l-1))
        if k>common:
            drop+=(k-common)*(c-cost(k-1,l))
        if l>common:
            drop+=(l-common)*(c-cost(k,l-1))
        assert 0<=drop<=2*c
        assert k+l-(k+l>0)>=c/2
critical=brentq(lambda e:1-4*e-(96-32*b)*e*e,.08,.1)
print("disk lens mean %.9f  eta bound %.9f"%(b,critical))
for e in (1/12,.09,critical):
    w=2*e/(1+8*e)
    gap=1-12*e+16*e*b*w
    for x,u in product([0,1],[0,2]):
        rhs=-1+4*e*(1+x-u*x/2)+4*e*(1-x)*(2-4*w*b-(1-4*w)*u)+2*w*u
        assert rhs<=-gap+2.e-14
    print("eta %.8f w %.8f drift margin %.8f"%(e,w,gap))

def mean_influence(z,beta):
    eps=(1-tanh(z*beta))/2
    def diff(s):
        return (tanh((s+1)*beta)-tanh((s-1)*beta))/2
    # Binomial convolution of the two classes of signed fields.
    vals=[]
    for m in range(z):
        probs=np.array([1.])
        for j in range(z-1):
            p=eps if j<m else 1-eps
            probs=np.convolve(probs,[1-p,p])
        vals.append(sum(pk*diff(2*k-(z-1)) for k,pk in enumerate(probs)))
    return max(vals)
for z in (4,6):
    naive=atanh(2/z)/2
    root=brentq(lambda t:z*mean_influence(z,t)-1,naive,.65)
    # Re-evaluate directly at explicit temperatures, enumerating signed neighbors.
    beta=.286 if z==4 else .180
    eps=(1-tanh(z*beta))/2
    vals=[]
    states=list(product([-1,1],repeat=z-1))
    for fields in states:
        v=0.
        for spins in states:
            prob=1.
            for a,s in zip(fields,spins):
                prob*=(1-eps if a==s else eps)
            v+=prob*(tanh((sum(spins)+1)*beta)-tanh((sum(spins)-1)*beta))/2
        vals.append(v)
    assert z*max(vals)<1
    assert abs(max(vals)-mean_influence(z,beta))<2e-14
    print("z=%d basic=%.8f checker crossing=%.8f beta=%.5f factor=%.8f"%(z,naive,root,beta,z*max(vals)))

# Direct rational enclosure of both explicit checkerboard contractions.
from fractions import Fraction as F
def exp_bounds(x):
    term=F(1)
    total=F(1)
    for j in range(1,33):
        term*=x/j
        total+=term
    return total,total+(term*x/33)/(1-x/34)
def p_bounds(h,t):
    if h<0:
        lo,hi=p_bounds(-h,t)
        return 1-hi,1-lo
    a,b=exp_bounds(2*t*h)
    return a/(1+a),b/(1+b)
for z,t,cap in ((4,F(143,500),F(998,1000)),(6,F(9,50),F(997,1000))):
    pe=p_bounds(-z,t)[1]
    pm=p_bounds(z,t)[1]
    for m in range(z):
        tot=F(0)
        for spins in product([-1,1],repeat=z-1):
            prob=F(1)
            for j,s in enumerate(spins):
                prob*=pe if (s>0)==(j<m) else pm
            tot+=prob*(p_bounds(sum(spins)+1,t)[1]-p_bounds(sum(spins)-1,t)[0])
        assert z*tot<cap
    print('Rational certificate at',t,'factor below',cap)
