"""Local freeness, periods of the physical control counts and actual spin lifts."""
import numpy as np
from itertools import product

def local():
    I=np.eye(2,dtype=int)
    i=np.diag([2,-2]);j=np.array([[0,1],[-1,0]])
    assert np.all((i@i+I)%5==0) and np.all((j@j+I)%5==0) and np.all(i@j==-j@i)
    G=[I+2*a for a in (i,-i,j,-j)]
    for k,A in enumerate(G):
        for l,B in enumerate(G):
            assert bool(np.any((A@B)%5))==(k^1!=l)
    print("16 rank-one products modulo five checked")

def step(bits):
    a=list(bits);count=0;gates=[]
    for first in (0,1):
        for x in range(first,len(a)-1,2):
            c=a[x+1];count+=c
            gates.append((x,c))
            a[x],a[x+1]=a[x+1],a[x]
    return tuple(a),count,gates

def primitive(L):
    seen=set();total=0;example=None
    for w in product((0,1),repeat=L):
        if w in seen:continue
        bits=w;counts=[]
        while bits not in seen:
            seen.add(bits)
            bits,c,gate=step(bits)
            counts.append(c)
        if len(counts)==L:
            assert all(counts!=counts[j:]+counts[:j] for j in range(1,L))
            total+=L;example=w
    print("L",L,"primitive words",total,"of",2**L)
    return example

def lifted(w):
    # Follow labelled qubits through a complete cycle, then reconstruct one actual sector.
    generators=[(np.eye(2)+2*A)/np.sqrt(5) for A in
                (np.diag([1j,-1j]),np.array([[0,1],[-1,0]]))]
    L=len(w);history=[];bits=w;V=[np.eye(2) for _ in w];labels=list(range(L))
    for j in range(L):
        bits,c,gates=step(bits);history.append((c,gates))
        for k,a in gates:
            p=labels[k];V[p]=generators[a]@V[p]
            labels[k],labels[k+1]=labels[k+1],labels[k]
    assert labels==list(range(L)) and bits==w
    axes=[np.linalg.eig(v)[1][:,0] for v in V]
    z=[x.copy() for x in axes]
    S=np.zeros((L,L),complex)
    for r,(c,gates) in enumerate(history):
        for k,a in gates:
            z[k],z[k+1]=z[k+1],generators[a]@z[k]
        S[(r+1)%L,r]=np.exp(.193j*c)
    amp=np.prod([np.vdot(u,v) for u,v in zip(axes,z)])
    assert abs(abs(amp)-1)<1.e-12
    S[0,-1]*=amp
    angles=np.sort(np.angle(np.linalg.eigvals(S)))
    gaps=np.diff(np.r_[angles,angles[0]+2*np.pi])
    ratios=gaps/np.roll(gaps,1)
    assert np.max(abs(ratios-1))<1.e-11
    print("return overlap magnitude",round(abs(amp),9),"minimum ratio",round(np.minimum(ratios,1/ratios).min(),9))

local()
for L in (4,6,8,10,12):lifted(primitive(L))
