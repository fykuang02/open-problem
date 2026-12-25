"""Orbit diagonalization and exact moment checks for the period-three state."""
import os
for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from math import factorial, sqrt
from scipy.linalg import eigh
from scipy.optimize import brentq

def check(n):
    m=n//3
    x=sum(1<<i for i in range(0,n,3))
    def step(z):return (z>>1)|((z&1)<<(n-1))
    states=[r for r in range(1<<n) if not (r&(r>>1) or (r&1 and r>>(n-1)))]
    lookup={}
    orbits=[]
    for r in states:
        if r in lookup:continue
        q=r; j=0
        while q not in lookup:
            lookup[q]=len(orbits),j
            j+=1; q=step(q)
        assert q==r
        orbits.append((r,j))
    def edges(q):
        return [q^(1<<i) for i in range(n)
                if not q&((1<<((i-1)%n))|(1<<((i+1)%n)))]
    # Exact path count for powers through 2m, with no momentum projection.
    v={x:1}
    for k in range(1,2*m+1):
        y={}
        for r,c in v.items():
            for t in edges(r):y[t]=y.get(t,0)+c
        v=y
        target=factorial(2*m)//2**m if k==2*m else 0
        assert v.get(step(x),0)==v.get(step(step(x)),0)==target
        if k==4:assert v[x]==3*m*m
    out=[]
    for h in (0,1):
        ids={i:d for d,i in enumerate(i for i,(q,l) in enumerate(orbits) if h==0 or l%3==0)}
        H=np.zeros((len(ids),)*2,complex)
        for i,j in ids.items():
            q,l=orbits[i]
            for r in edges(q):
                a,b=lookup[r]
                if a in ids:
                    H[ids[a],j]+=sqrt(l/orbits[a][1])*np.exp(2j*np.pi*h*(b%3)/3)
        assert np.max(abs(H-H.conj().T))<1.e-12
        E,U=eigh(H)
        z=ids[lookup[x][0]]
        w=abs(U[z])**2
        assert abs(w.sum()-1)<1.e-10
        assert abs(w@(E**2)-m)<1.e-9
        assert abs(w@(E**(2*m))-v[x]-(2 if h==0 else -1)*target)<1.e-6*target
        assert np.max(abs(H@U-U*E[None,:]))<1.e-9
        # Fold the chiral pair, sum all lines unresolved at 1e-8.
        pairs=[]
        for a in np.argsort(abs(E)):
            t=abs(E[a]); p=w[a]
            if not pairs or t-pairs[-1][0]>1.e-8:pairs.append([t,p])
            else:pairs[-1][1]+=p
        pairs[0][0]=0. if pairs[0][0]<1.e-8 else pairs[0][0]
        out.append((h,len(ids),pairs,E,w))
    def signal(t):
        return sum((h+1)*float(w@np.cos(E*t)) for h,d,p,E,w in out)/3
    def der(t):
        return -sum((h+1)*float((w*E)@np.sin(E*t)) for h,d,p,E,w in out)/3
    # A fixed window removes ambiguity about resolving tiny first-time ripples.
    ts=np.linspace(2.,6.,801)
    i=np.argmax([signal(t)**2 for t in ts])
    t=brentq(der,ts[i-1],ts[i+1]) if i not in (0,len(ts)-1) else ts[i]
    print("N=%d dim=%d window sample t=%.7f A=%.7f F=%.7f"%(n,len(states),t,signal(t),signal(t)**2))
    rows=[]
    for h,d,pairs,E,w in out:
        zero=sum(w for a,w in pairs if a==0)
        print(" k index",h,"dim",d,"zero weight %.7f"%zero)
        rows.append([(w*(1+h)/3,a,h) for a,w in pairs if a>0])
    lead=sorted(rows[0]+rows[1],reverse=True)
    print(" k    E          mass       contribution")
    for W,a,h in lead[:4]:
        print(" %d   %.7f  %.7f  % .7f"%(h,a,W,W*np.cos(t*a)))
    tail=sum(W for W,a,h in lead[4:])
    print(" omitted nonzero mass %.7f"%tail)
for n in (9,12,15,18,21):check(n)
