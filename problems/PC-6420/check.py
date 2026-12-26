"""Full heat-bath dynamics on a six-site ladder with independent initial bits."""
import numpy as np
from scipy.linalg import expm
from scipy.special import xlogy

n = 6
bits = np.arange(n)
states = np.arange(1 << n)
spins = 2*((states[:,None] >> bits)&1)-1
edges = [(0,1,1),(1,2,-1),(3,4,-1),(4,5,1),(0,3,-1),(1,4,1),(2,5,1)]
J = np.zeros((n,n))
for i,j,z in edges:
    J[i,j] = J[j,i] = z
beta = .82
rates = (1-spins*np.tanh(beta*spins@J))/2
L = np.zeros((len(states),len(states)))
for j in bits:
    L[states,states^(1<<j)] = rates[:,j]
L[states,states] = -rates.sum(axis=1)
pi = np.exp(beta*np.sum((spins@J)*spins,axis=1)/2)
pi /= pi.sum()
assert np.max(abs(pi@L))<1.e-14
walsh = np.array([spins[:,(s >> bits)&1 == 1].prod(axis=1) for s in states])
deg = (spins>0).sum(axis=1)
def project(f,mask):
    sums = np.zeros_like(f)
    np.add.at(sums,states&mask,f)
    return sums[states&mask]/2**(n-int(deg[mask]))

r = .70
rho = .42
# Use maximum graph degree three and a radius-two packing bound of six.
c = -np.log(1-(1-np.exp(-4))/4)/6
print('time MI/site mean_q twin_rho revealed_power/2 projection_error_above_1e-12')
for t in (1.,3.,9.,27.):
    K = expm(t*L)
    I = np.sum(xlogy(K,K/K.mean(axis=0)))/len(K)
    f = K@spins
    coeff = (walsh@f/len(states))**2
    assert np.max(coeff[deg%2==0]) < 1.e-22
    assert np.max(np.exp(c*deg)@coeff) <= 1+1.e-12
    q = coeff.sum(axis=0)
    twin = rho**deg@coeff
    kernel = np.prod((1+rho*spins[:,None,:]*spins[None,:,:])/2,axis=2)
    assert np.max(abs((f*(kernel@f)).mean(axis=0)-twin))<1.e-12
    assert np.all(twin<=rho*q+1.e-12) and np.all(twin>=q**(1+abs(np.log(rho))/c)-1.e-12)
    weighted = r**np.maximum(0,deg-1)*(1-r)
    side = 0.
    err = 0.
    # On this irregular graph sum over all input sites before using MI.
    for j in bits:
        y=f[:,j]
        a=0.
        for mask in states:
            if mask >> j & 1:
                continue
            delta=project(y,mask | (1 << j))-project(y,mask)
            a += r**deg[mask]*(1-r)**(n-deg[mask])*np.mean(delta**2)
        check=weighted@((spins[:,j]>0)*coeff[:,j])
        err=max(err,abs(a-check))
        side+=a/2
    assert side<=I+1.e-11 and err<1.e-12
    print(int(t),*(format(x,'.8g') for x in (I/n,q.mean(),twin.mean(),side/n)),int(err>1.e-12))
