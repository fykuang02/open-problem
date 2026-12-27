"""A cubic Anderson minor. Integrate the nearest-state weights independently."""
import numpy as np
from itertools import product
from scipy.integrate import quad
from scipy.optimize import brentq

rng = np.random.default_rng(15241)
L, W, target = 3,16.5,0.
sites = list(product(range(L),repeat=3))
n = len(sites)
dist = lambda a,b: sum(min(abs(x-y),L-abs(x-y)) for x,y in zip(a,b))
H = np.array([[float(dist(a,b)==1) for b in sites] for a in sites])
H += np.diag(rng.uniform(-W/2,W/2,n))
e,V = np.linalg.eigh(H[1:,1:])
w = abs(V.T@H[1:,0])**2
def values(x):
    H[0,0] = x
    return np.linalg.eigh(H)
def pick(x):
    lam,Q = values(x)
    i = np.argmin(abs(lam-target))
    return i,lam[i],abs(Q[0,i])**2

a,b=-W/2,W/2
left,right = values(a)[0],values(b)[0]
edges = [a,b]
for j in range(n-1):
    def switch(x):
        lam = values(x)[0]
        return lam[j]+lam[j+1]-2*target
    if switch(a)<0<switch(b):
        edges.append(brentq(switch,a,b))
edges.sort()
assert len(edges)<=4
for l,r in zip(edges,edges[1:]):
    i,E,amp = pick((l+r)/2)
    assert abs(E+(w/(e-E)).sum()-(l+r)/2)<1e-9
    assert abs(1/(1+(w/(e-E)**2).sum())-amp)<1e-9
    lo,hi=values(l)[0][i],values(r)[0][i]
    m=(hi+lo)/2
    h=(hi-lo)/2
    bmid = 1+(w/((e-m)**2+h*h)).sum()
    for q in (1.,1.25,2.,3.):
        actual=quad(lambda x:pick(x)[2]**q,l,r,epsabs=1.e-13)[0]
        via=quad(lambda t:(1+(w/(e-t)**2).sum())**(1-q),lo,hi,epsabs=1.e-13)[0]
        assert abs(actual-via)<1.e-9
        ratio=actual/((hi-lo)*bmid**(1-q))
        assert .5*8**(1-q)-1.e-8<=ratio<=4**(q-1)+1.e-8
        print(f"rank={i+1}, q={q:g}, integral/midpoint={ratio:.6f}")

# Bipartite minor control. Equality for staggered potentials at zero energy.
for side in (4,6):
    X=np.array(list(product(range(side),repeat=3)))
    z=np.abs(X[:,None,:]-X[None,:,:])
    graph=(np.minimum(z,side-z).sum(axis=2)==1).astype(float)
    T=graph[1:,1:]
    hh=graph[1:,0]
    odd=X[1:].sum(axis=1)%2==1
    D=W/2
    u=np.linalg.solve(D*D*np.eye(len(hh))+T@T,hh)
    assert np.linalg.norm(u[~odd])<1e-13
    edge=1+hh@u
    def bval(v,z):
        return 1+np.linalg.norm(np.linalg.solve(T+np.diag(v-z),hh))**2
    sat=bval(np.where(odd,D,-D),0)
    assert abs(sat-edge)<1e-12
    for j in range(20):
        v=rng.uniform(-D,D,len(hh))
        z=complex(rng.normal(),rng.uniform(.02,.1))
        bound=edge+np.sum((D**2-(v-z.real)**2-z.imag**2)*u*u)
        assert bval(v,z)>=bound-1e-12
    print("side %d staggered edge %.9f and 20 complex minor tests passed"%(side,edge))
