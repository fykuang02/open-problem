"""Direct full-cycle trace with open ends and random nonuniform angles."""
import numpy as np
from fractions import Fraction as Q
rng=np.random.default_rng(90571)
count=0
for n in (2,3,4,5,6):
    x,z=rng.uniform(-6,6,(2,n))
    J=np.r_[0,rng.uniform(-6,6,n-1),0.]
    J[1]=np.pi
    a=-np.cos(x)
    b=a*a-np.sin(x)**2*np.cos(z)*np.cos(J[:-1])*np.cos(J[1:])
    X=np.array([[1.+0j]])
    for h in x:
        X=np.kron(X,np.cos(h/2)*np.eye(2)-1j*np.sin(h/2)*np.array([[0,1],[1,0]]))
    S=1-2*((np.arange(2**n)[:,None]>>np.arange(n-1,-1,-1))&1)
    U=X*np.exp(-.5j*(S@z+(S[:,1:]*S[:,:-1])@J[1:-1]))
    for m,target in [(1,a),(2,b)]:
        diag=(-1)**m*np.diag(S.T@(abs(np.linalg.matrix_power(U,m))**2)@S)/2**n
        assert max(abs(diag-target))<1e-12
        count+=n
print("Full-matrix moment comparisons",count)
angles=np.linspace(0,2*np.pi,4001)
y=1-np.cos(angles)
for M in (2,9,32,127,511):
    F=abs(sum(np.exp(1j*k*angles)for k in range(M))/M)**2
    assert max(F-1+y/2)<=2/M+1e-12
    for lam in np.linspace(-2,2,129):
        assert max(F-(1-lam*y)**2)<=4/M+1e-12
a,b=Q(4,5),Q(16,25)
w=1-2*(1-a)**2/(3-4*a+b)
assert Q(3,5)*w<Q(1,2)<Q(3,5)*(1+a)/2
print("Kernel checks passed. Long fraction 3/5, bounds",Q(3,5)*(1+a)/2,Q(3,5)*w)
