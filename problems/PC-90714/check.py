"""Geometric and finite combinatorial checks, with no late-time extrapolation."""
import math
from itertools import combinations
import numpy as np

rng=np.random.default_rng(878041)
v,L=.57,48.
def run(x,angles,z,new):
    for row in z:
        old=angles
        delta=x[:,None,:]-x[None,:,:]
        w=np.sum((delta-L*np.round(delta/L))**2,axis=2)<=1.
        angles=np.angle(w@np.exp(1j*angles))+row
        a=angles if new else old
        x=(x+v*np.column_stack((np.cos(a),np.sin(a))))%L
    return np.exp(1j*angles)

for t in (1,3,5):
    N=530
    R=1+(1+2*v)*t
    x=rng.uniform(0,L,(N,2))
    x[:24]=rng.uniform(0,.7,(24,2))
    x[24:48]=L-rng.uniform(0,.7,(24,2))
    theta=rng.uniform(-np.pi,np.pi,N)
    z=rng.uniform(-.93,.93,(t,N))
    y=x-x[0]
    inside=np.linalg.norm(y-L*np.round(y/L),axis=1)<=R
    for new in (False,True):
        full=run(x,theta,z,new)[0]
        restricted=run(x[inside],theta[inside],z[:,inside],new)[0]
        rotated=run((2*x[0]-x[inside])%L,theta[inside]+np.pi,z[:,inside],new)[0]
        assert abs(full-restricted)<1.e-11 and abs(full+rotated)<1.e-11
    print("time, agents in test ball", t,inside.sum())
for k in range(1,4):
    slots=list(range(2*k))
    possible=list(combinations(slots,2))
    covered=0
    for mask in range(1<<len(possible)):
        degree=set()
        parts=[{j} for j in slots]
        for i,(a,b) in enumerate(possible):
            if (mask>>i)&1:
                degree.update([a,b])
                union=set.union(*(s for s in parts if a in s or b in s))
                parts=[s for s in parts if not s&union]+[union]
        if len(degree)==2*k:
            assert 2*k-len(parts)>=k
            covered+=1
    p=.01
    assert sum(math.comb(len(possible),m)*p**m for m in range(k,2*k))<=2*(2*math.e*k*p)**k
    print("slots and graphs with no isolated vertex",2*k,covered)
