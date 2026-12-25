"""Independent check of the phase integral, density factors and two-site dynamics."""
from math import pi,sqrt,log,sin,cos
from scipy.integrate import quad
from scipy.special import entr
import numpy as np
from itertools import product

def entropy(q):
    p=min(1.,max(0.,q))
    return entr(p)+entr(1.-p)
def integrate(f,a,b):return quad(f,a,b,epsabs=2e-10,epsrel=1e-10,limit=200)[0]
def raw(q):return 2*integrate(lambda x:entropy(q/(1+x*x)),0,np.inf)
def exact(q):
    r=sqrt(1-q)
    return 2*pi*(q*(log(1+r)-.5*log(q))+1-r)
for q in (.001,.1,.4,.8,1.):
    a,b=raw(q),exact(q)
    print('q %.4g raw %.11f exact %.11f'%(q,a,b))
    assert abs(a-b)<3e-9
cat=integrate(lambda t:-log(np.tan(t)),0,pi/4)
C=cat+pi/2-1.5
avg=integrate(lambda t:raw(sin(t)**2),0,pi/2)/(2*pi)
print('direct phase average /4 %.11f, closed %.11f'%(avg,C))
assert abs(avg-C)<2e-8
def check(d,t):
    H=np.array([[d,1.],[1.,-d]])/2
    eig,U=np.linalg.eigh(H)
    p=abs(((U*np.exp(-1j*eig*t))@U.T)[0,1])**2
    return abs(p-sin(t*sqrt(1+d*d)/2)**2/(1+d*d))
err=max(check(x+(a-b)/2,t) for x,t,a,b in product([-.1,.4,2.,8.],[.1,3.,10.,42.],[-1,1],[-1,1]))
print('two-state exchange probability error %.3g'%err)
assert err<1e-12
print('PASS. No extrapolation in disorder, chain length or time used for the theorem.')
