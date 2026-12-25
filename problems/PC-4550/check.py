"""Finite matrix check of the rotation and a seeded test of the analytic cluster law."""
import numpy as np
from scipy.linalg import expm,eigvalsh
rng=np.random.default_rng(4550)
for R in (1,2):
    n=6
    words=np.arange(2**n)
    z=1-2*((words[:,None]>>np.arange(n))&1)
    energies=6*z@rng.normal(size=n)
    for j in range(1,R+1):
        energies+=(z[:,:-j]*z[:,j:])@rng.normal(size=n-j)
    delta=np.sqrt(2*np.pi*(36*n+sum(n-j for j in range(1,R+1))))/2**(n+1)
    F=np.zeros((2**n,2**n))
    for j in range(n):
        F[words,words^(1<<j)]=1.
    den=energies[None,:]-energies[:,None]
    t=delta**.75
    S=np.divide(-t*F,den,out=np.zeros_like(den),where=(F!=0))
    H0=np.diag(energies)
    assert np.linalg.norm(S@H0-H0@S+t*F)<1.e-10
    # Two distinct tilted boundary Hamiltonians have eigenvalues +-d/2.
    beta=np.empty((2**n,2,2))
    beta[z[:,0]>0]=np.diag([.25,-.25])
    beta[z[:,0]<0]=[[0.,1.],[1.,0.]]
    boundary=np.einsum('ijk,im->ijmk',beta,np.eye(2**n)).reshape(2**(n+1),-1)
    unp=np.kron(H0,np.eye(2))+delta*boundary
    full=unp+t*np.kron(F,np.eye(2))
    O=np.kron(expm(S),np.eye(2))
    err=np.linalg.norm(O@full@O.T-unp,2)
    assert max(abs(eigvalsh(full)-eigvalsh(unp)))<=err+1.e-11
    assert err<=2*np.linalg.norm(S,2)*(t*n+delta)+1.e-11
    print("range",R,"first-order rotation identities and spectral bound passed")

def gapcdf(q):
    def G(a):
        return np.exp(-.5*(a+.5*(min(a,.5)+min(a,2.))))
    e=lambda k:.5*(G(.5*k)+G(2*k))
    return (2*q+e(1+1/q)-q*e(1+q))/(1+q)

x=np.cumsum(rng.exponential(2.,250000))
d=rng.choice([.5,2.],len(x))
gaps=np.diff(np.sort(np.r_[x,x+d]))[10:-10]
rat=np.minimum(gaps[1:]/gaps[:-1],gaps[:-1]/gaps[1:])
for q in [.25,.5,.75,1.]:
    obs=np.mean(rat<=q)
    assert abs(gapcdf(q)-obs)<.005
    print("ratio %.2f | analytic %.7f | sampled %.7f"%(q,gapcdf(q),obs))
