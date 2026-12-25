"""Finite matrix checks. A phase sample is only a test of a bound, not a time average."""
import numpy as np
from scipy.linalg import expm, svd
from scipy.special import logsumexp
rng=np.random.default_rng(212)
def data(N,d,r,eta):
    q=r**0.5
    a,b=d,1.
    B=a*np.eye(N)+b*np.eye(N,k=-1)
    U,s,Vh=svd(B)
    l=np.arange(1,2*N+1)
    D=q**(l-1.)
    H=np.diag(1j*eta*(-1.)**(l+1))
    for j,t in enumerate(np.resize([a,b],2*N-1)):
        H[j,j+1]=t/q
        H[j+1,j]=q*t
    G=H/D[:,None]*D[None,:]
    assert np.allclose(G[::2,1::2],B)
    assert abs(U[0,0]*Vh[0,-1])>=(a/(a+b))**2/N**3-1e-13
    if N==6:
        t=.57
        assert np.allclose(expm(-1j*t*H),D[:,None]*expm(-1j*t*G)/D[None,:])
        if eta>s[-1]:
            W=expm(-1j*60*H)
            weights=(np.abs(W)**2).sum(axis=0)
            Y=weights@l/weights.sum()/(2*N)
            assert abs(Y-left(N,d,r,eta))<1e-7
    return U,s,Vh,D
def left(N,d,r,eta):
    U,s,Vh,D=data_no_check(N,d,r)
    g=np.sqrt(eta**2-s[-1]**2)
    y=np.column_stack([U[:,-1],1j*Vh[-1]*s[-1]/(g+eta)]).ravel()/D
    p=np.abs(y)**2
    return (p@np.arange(1,len(p)+1))/(2*N*p.sum())
def data_no_check(N,d,r):
    U,s,Vh=svd(d*np.eye(N)+np.eye(N,k=-1))
    return U,s,Vh,r**(np.arange(2*N)/2.)
for d,r,eta in [(.45,.8,.6),(.65,.51,.6),(1.45,.8,1.2),(1.45,.8,.45)]:
    print('a/b, r, eta',d,r,eta)
    for N in [6,12,24,36]:
        U,s,Vh,D=data(N,d,r,eta)
        if eta>s[-1]:
            print('N',N,'dominant-mode P',format(left(N,d,r,eta),'.6f'))
        else:
            assert s[-1]**2-eta**2 >= 2*(d-1)*(1-np.cos(np.pi/(N+1)))-1e-12
    N=12
    U,s,Vh,D=data(N,d,r,0.)
    c=U[0]*Vh[:,-1]
    # Independent torus phases test the exposed-coefficient inequality.
    y=np.abs(np.sin(2*np.pi*rng.random((40000,N)))@c)
    assert np.log(y).mean()>np.log(abs(c[0])/2)-.05
    theta=2*np.pi*rng.random(N)
    W=np.empty((2*N,2*N),complex)
    W[::2,::2]=(U*np.cos(theta))@U.T
    W[1::2,1::2]=(Vh.T*np.cos(theta))@Vh
    W[::2,1::2]=-1j*(U*np.sin(theta))@Vh
    W[1::2,::2]=W[::2,1::2].T
    p=(abs(D[:,None]*W/D[None,:])**2).sum(axis=0)
    distance=np.arange(2*N-1,-1,-1)
    z=logsumexp(np.log(p)-np.log(p.sum())-distance*np.log(r))
    assert z<=np.log(2*N)-2*np.log(abs(W[0,-1]))+1e-10
print('Gauge, finite-time, singular-vector, phase and distance checks passed.')
