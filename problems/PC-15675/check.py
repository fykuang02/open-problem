"""Finite-temperature parity and entropy check with noncommuting spin couplings."""
from itertools import product
from functools import reduce
from math import exp,log
import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp

# Physical gaps and reorganization energies in units of the Zeeman gap
w=np.array([16.,19.,1.7])
l=np.array([.4,.4,.2])
c=np.sqrt(w*l)
beta=2.
mu=10.
cost=np.sum(c*c/(w-np.array([mu,mu,0])))
logratio=sum(np.log1p(-np.exp(-beta*w[:2]))-np.log1p(-np.exp(-beta*(w[:2]-mu))))
lim=lambda e:(e+cost+(log(2.)+logratio)/beta)/mu
p0=1-np.prod(1-np.exp(-beta*w[:2]))
print("Cost, error bounds and guaranteed separation",*(f"{a:.8f}" for a in (cost,lim(0)+p0,lim(1)+p0,1-2*p0-lim(0)-lim(1))))
assert 1-2*p0-lim(0)-lim(1)>.23
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
spin=np.diag([0.,1.])
def kron(xs):return reduce(np.kron,xs)
for q in (3,4,5):
    ns=np.array(list(product(range(q),repeat=3)))
    en=ns@w
    num=ns[:,0]+ns[:,1]
    lowering=np.diag(np.sqrt(np.arange(1,q)),1)
    H=np.kron(spin,np.eye(len(ns)))+np.diag(np.tile(en,2))
    for i,s in enumerate([X,Y,Z]):
        H=H+c[i]*kron([s]+[lowering+lowering.T if j==i else np.eye(q) for j in range(3)])
    par=np.kron([1,-1],(-1.)**num)
    assert np.max(abs(H*(par[None,:]-par[:,None])))<1e-13
    E,U=eigh(H)
    free=logsumexp(-beta*en)
    deformed=logsumexp(-beta*np.linalg.eigvalsh(H-mu*np.diag(np.tile(num,2))))-free
    finite_ratio=logsumexp(-beta*(en-mu*num))-free
    assert deformed<=log(2.)+beta*cost+finite_ratio
    # Truncate only for this direct dynamical check.
    prob=np.exp(-beta*en-free)
    err=[0.,0.]
    for t in (0.,.13,.9,4.,37.):
        propagator=(U*np.exp(-1j*t*E))@U.conj().T
        for i in (0,1):
            spins=np.arange(len(ns))*1+i*len(ns)
            weight=abs(propagator[:,spins])**2@prob
            err[i]=max(err[i],weight.reshape(2,-1)[1-i].sum())
            assert np.tile(num,2)@weight<=lim(i)+1.e-10
    print("cutoff",q,"deformed log ratio and max flip errors",*(f"{x:.7f}" for x in [deformed]+err))
print("No dynamics bound is inferred from a cutoff.")
