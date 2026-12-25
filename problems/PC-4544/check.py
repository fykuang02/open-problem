"""Check isolated-pair loss, restoration of exchange, and threshold intensity."""
import numpy as np
from itertools import product
from scipy.optimize import brentq


def F(d):
    return (2*d**4+3*d*d+6)/(4*(1+d*d)*(d**4+4))


def loss(W,d,T,pair_only):
    fields = W*np.array([-.874,.328,.05,.05,-.592,.975])
    fields[2] += d
    st = list(product((0,1),repeat=6))
    H = np.zeros((64,64))
    for k,x in enumerate(st):
        H[k,k] = np.dot(x,fields)
        for i in range(5):
            H[k,k] += (x[i]-.5)*(x[i+1]-.5)
            if x[i]!=x[i+1] and (i==2 or not pair_only):
                y = x[:i]+(x[i+1],x[i])+x[i+2:]
                H[k,st.index(y)] = .5
    E,V = np.linalg.eigh(H)
    # exact integration of the cosine at every Bohr frequency
    kernel = np.sinc((E[:,None]-E[None,:])*T/np.pi)
    return np.array([1-np.sum(kernel*((V.T*(2*z-1))@V)**2)/64
                     for z in np.array(st).T])


W,T = 40000,4000
for d in (.0,.23,.7,1.6,-2.2):
    target = F(d)*np.array([0,0,1,1,0,0])
    pair = loss(W,d,T,True)
    full = loss(W,d,T,False)
    print("d=%5.2f F=%.7f isolated error=%.2e full error=%.2e" %
          (d,F(d),max(abs(pair-target)),max(abs(full-target))))
    assert max(abs(pair-target)) < 1/T
    assert max(abs(full-target)) < .0005
a = brentq(lambda d: F(d)-.25,0,5)
print("h=1/4 radius=%.9f limiting void at L=W=%.9f" % (a,np.exp(-a)))
assert abs(a**6-a**4+a**2-2)<1e-10
# For a uniform pair the probability of a hit is a/W-a^2/(4W^2).
# Validate this independently by midpoint quadrature over the first field.
for W in [25,200]:
    b = W*((np.arange(200000)+.5)/100000-1)
    p = np.mean(np.minimum(W,b+a)-np.maximum(-W,b-a))/(2*W)
    assert abs(p-(a/W-(a/(2*W))**2)) < 1e-10
