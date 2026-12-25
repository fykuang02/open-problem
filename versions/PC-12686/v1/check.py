"""Tests of the variance coefficient and local cut matrices."""
import itertools as it
import numpy as np
rng=np.random.default_rng(12686)
for z in range(100):
    r=rng.integers(1,6,size=9)
    d=int(rng.integers(1,9))
    beta=.33
    p=np.exp(-beta*np.arange(len(r)))
    p/=r@p
    w=np.repeat(p[:-d],np.minimum(r[:-d],r[d:]))
    q=np.exp(-beta*d)
    m=1-.5*(1+q)*sum(w)
    for test in [np.ones(len(w)),rng.uniform(.1,3,len(w))]:
        test=test/np.sqrt(w@test**2)
        b=w@test
        v1=1-b*b
        v2=q-(q*b)**2
        assert .5*(v1+v2/q)>m-1e-12
        if np.ptp(test)==0:assert abs(.5*(v1+v2/q)-m)<1e-12
print("100 multiplicity and equal-singular-value tests passed.")
for l in range(2,10):
    for i,j in it.combinations(range(2**l),2):
        w=(j-i)&-(j-i)
        assert (j^i)&w
print("Dyadic mandatory-bit test through 512 energies passed.")
U=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))[0]
paulis=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
cut=[]
for mask in range(1,15):
    P=U@np.diag([(mask>>i)&1 for i in range(4)])@U.conj().T
    for leg in [0,1]:
        ops=[np.kron(A,np.eye(2)) if leg else np.kron(np.eye(2),A) for A in paulis]
        M=np.stack([(A@P-P@A).ravel() for A in ops])
        cut.append(np.linalg.eigvalsh((M@M.conj().T).real)[0])
assert min(cut)>1e-7
print("All 28 local direction tests passed, smallest trace Gram eigenvalue %.6f"%min(cut))
