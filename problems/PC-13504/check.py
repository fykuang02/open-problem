"""Finite checks for the spatial charge action and covering count."""
from itertools import combinations, permutations
from math import factorial, log1p, pi
import numpy as np
from scipy.integrate import quad
from scipy.special import j0

for q in (.025, .5, 1.):
    for U in (1., 1./q):
        z = quad(lambda w: U/((w+q*q)*(w+q*q*(1+U))), 0, np.inf)[0]
        assert abs(z*q*q-log1p(U)) < 1.e-10
print("six frequency integrals verified")


def radial(R, coulomb=True):
    def fn(x):
        return (1-j0(x*R))*(log1p(1/x) if coulomb else 1)/x
    return quad(fn, 0, 1, limit=5000, epsabs=1.e-9, epsrel=1.e-10)[0]/pi


print("R   Coulomb slope*2pi/log(R)^2   screened slope*pi/log(R)")
for R in (20, 100, 500, 2000):
    a = radial(R)*2*pi/np.log(R)**2
    b = radial(R, False)*pi/np.log(R)
    print("%d %.7f %.7f" % (R, a, b))
assert abs(a-1)<.1 and abs(b-1)<.05
# Charges at 0,R are positive and 1,R+1 negative. Local matching cancels long paths.
for R in (30, 300):
    cost = 2*radial(1)+radial(R+1)+radial(R-1)-2*radial(R)
    print("neutral four-site cost %.8f vs assigned long paths %.8f" %
          (cost, radial(R+1)+radial(R-1)))
    assert abs(cost-2*radial(1)) < .01

sites = np.array(list(np.ndindex((3, 3))))
dist = np.linalg.norm(sites[:, None]-sites[None, :], axis=2)
K, H = (1+dist)**-3, np.exp(-np.log1p(dist)**2)
k, h = K.sum(axis=1).max(), H.sum(axis=1).max()


def tree(x):
    if len(x) == 1:
        return 1.
    if len(x) == 2:
        return K[x[0], x[1]]
    return sum(K[i, j]*K[i, l] for i, j, l in permutations(x))/2


for p in (1, 2, 3):
    total = 0.
    for X in combinations(range(9), p):
        for Y in combinations(set(range(9))-set(X), p):
            if 0 not in X+Y:
                continue
            match = [np.prod(H[X, z]) for z in permutations(Y)]
            total += (tree(X)+tree(Y))*sum(match)
    upper = 4*p**(p-2)/factorial(p-1)*h**p*k**(p-1)
    print("p=%d anchored tree-matching sum %.7f <= %.7f" % (p, total, upper))
    assert 0 < total <= upper

# The block/flux comparison is independent of the precise hopping kernel.
# Two periodic rows of four sites with both singleton and simultaneous transfers.
from scipy.linalg import eigh, eigvalsh

L = 4
pos = np.array(list(np.ndindex((2,L))))
states = list(combinations(range(2*L),L))
en = np.random.default_rng(13504).uniform(-1,1,len(pos))
dx = pos[None,:,1]-pos[:,None,1]
dx = np.where(abs(dx)>L/2,dx-L*np.sign(dx),dx)
distance = np.hypot(dx,pos[None,:,0]-pos[:,None,0])
H = np.zeros((len(states),)*2)
disp = np.zeros_like(H)
for i, x in enumerate(states):
    H[i,i] = sum(en[list(x)])+sum(.15/distance[j,l]**3 for j,l in combinations(x,2))
    for j,y in enumerate(states[:i]):
        X,Y = sorted(set(x)-set(y)),sorted(set(y)-set(x))
        if len(X)>2:
            continue
        z = min(permutations(Y),key=lambda p:max(distance[l,r] for l,r in zip(X,p)))
        dist2 = sum(distance[l,r] for l,r in zip(X,z))
        H[i,j] = H[j,i] = -(.021**len(X))/(1+dist2)
        disp[j,i] = sum(dx[l,r] for l,r in zip(X,z))
        disp[i,j] = -disp[j,i]
energies,vecs = eigh(H)
v = np.abs(vecs[:,0])
sel = np.array([0 in x for x in states])
tiny = min(np.linalg.norm(v[sel]),np.linalg.norm(v[~sel]))
gap = abs(eigvalsh(H[sel][:,sel])[0]-eigvalsh(H[~sel][:,~sel])[0])
coupling = np.linalg.norm(H[sel][:,~sel],2)
assert tiny*gap <= coupling+1.e-12
print("block norm %.7f <= %.7f" % (tiny,coupling/gap))
for phi in (.1,.5):
    change = eigvalsh(H*np.exp(1j*phi*disp/L))[0]-energies[0]
    bound = -v@(H*disp**2)@v*phi**2/(2*L**2)
    assert -1.e-12<change<=bound+1.e-12
    print("flux %.1f change %.9f <= %.9f"%(phi,change,bound))
