"""Independent finite two-cloud experiment for PC-10565. Only NumPy is needed."""
import numpy as np
from itertools import product
from math import sqrt

N = 6
d = 2**N
sites = (0, 1, 2, 21, 22, 23)
spin = [np.array(x,complex)/2 for x in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
def on(j,m):
    return np.kron(np.kron(np.eye(2**j),m),np.eye(2**(N-1-j)))
s = [[on(i,a) for a in spin] for i in range(N)]
dot = {(i,j):sum(a@b for a,b in zip(s[i],s[j])) for i in range(N) for j in range(i+1,N)}
def comm(a,b):return a@b-b@a
def ip(a,b):return np.einsum('ij,ji',a,b).real/d
def sample(eps,t):
    h=[np.zeros((d,d),complex) for _ in range(N)]
    for (i,j),op in dot.items():
        c=(sites[j]-sites[i])**(-2.4) if i//3==j//3 else eps
        h[i]+=c*op/2
        h[j]+=c*op/2
    H=sum(h)
    ev,U = np.linalg.eigh(H)
    u=(U*np.exp(1j*t*ev))@U.conj().T
    def evolve(a):return u@a@u.conj().T
    for i in range(N):
        deriv=[1j*comm(H,a) for a in s[i]]
        assert np.max(np.abs(h[i]-.25j*sum(comm(a,b) for a,b in zip(s[i],deriv))))<1e-12
    cS=ip(evolve(s[1][2]),s[4][2])
    cE=ip(evolve(h[1]),h[4])
    for q in ([v[2] for v in s],h):
        pol=sum(x*a for x,a in zip(sites,q))
        diff=evolve(pol)-pol
        m2=sum((sites[i]-sites[j])**2*ip(evolve(q[i])-q[i],q[j]) for i,j in product(range(N),repeat=2))
        assert abs(m2-ip(diff,diff))<2e-10
    return np.array((cS,cE))/eps**2
print('t   epsilon  spin/eps^2    energy/eps^2    errors to two-cloud limits')
for t in (.37,1.7,3.1):
    goal=np.array((t*t/16,3/64))
    for e in (0.04,0.01,0.0025,0.000625):
        vals=sample(e,t)
        print('%4.2f %.6f %.9f %.9f   %.3g %.3g'%(t,e,*vals,*abs(vals-goal)))
    assert np.max(abs(vals-goal))<5e-5
print('PASS. Checked the density commutator and both dipole identities at all 12 points.')
