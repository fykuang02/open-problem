"""Auxiliary finite checks. No fitting of the asymptotic exponent."""
from heapq import heapreplace
import numpy as np

rng = np.random.default_rng(3497)
def unitary(n):
    return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]

for _ in range(100):
    n,M=5,8
    p=rng.dirichlet(np.ones(n))
    s=np.sqrt(p)
    aa,bb=unitary(M)[:n],unitary(M)[:n]
    cond=s[:,None]*aa.conj()
    w=np.sum(abs(cond)**2,axis=0)
    tv=np.abs(w-1/M).sum()/2
    err=1-np.sum(abs(np.diag(bb.conj().T@cond))**2)
    for m in range(1,n+1):
        P=unitary(n)[:,:m]
        mass=(p*np.sum(abs(P)**2,axis=1)).sum()
        assert np.sqrt(mass) <= np.sqrt(m/M+tv)+np.sqrt(err)+1e-12
print("500 projection tests passed")
L=14
# Half filling. The spectral formula follows from the Slater determinant.
e=np.linalg.eigvalsh(.5*np.sinc(np.subtract.outer(np.arange(L),np.arange(L))/2))
p=np.array([1.])
for x in e:
    p=np.kron(p,[x,1-x])
assert np.isclose(p.sum(),1) and p.min()>=0
p=np.sort(p)[::-1]
for M in [2,4,8]:
    bins=[0.]*M
    for x in p: heapreplace(bins,bins[0]+x)
    tv=np.maximum(0,np.array(bins)-1/M).sum()
    lower=np.maximum(0,p-1/M).sum()
    assert tv>=lower-1e-12
    print(f"XX L={L} M={M} excess={tv:.9f} heavy-atom lower={lower:.9f}")
a=1/6
for g in np.linspace(.0001,a-.0001,1000):
    R=a+(np.sqrt(a)-np.sqrt(g))**2
    assert R+g<2*a
    s=1-np.sqrt(a/(R-a))
    assert abs(s*R-a*(1/(1-s)-(1-s))-g)<1e-9
print("1000 rate identities passed")
