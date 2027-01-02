"""Finite harmonic and spectral checks for the two separate calculations."""
from math import pi,exp,sqrt,factorial
import numpy as np

rng=np.random.default_rng(2063)
# contact identity with a finite square patch, all pairwise bonds
r=rng.standard_normal((11,3))
parts=[]
V=r[:,1,None]*np.array([1.,0.,0.])
for i in range(len(r)):
    for j in range(i):
        dx=r[i]-r[j]
        dx/=np.linalg.norm(dx)
        J=np.zeros((3,len(r)*3))
        J[:,3*i:3*i+3]=np.eye(3)
        J[:,3*j:3*j+3]=-np.eye(3)
        parts.append((dx@J,.017*(np.eye(3)-np.outer(dx,dx))@J))
D,S=map(np.vstack,zip(*parts))
def count(x):
    return np.sum(np.abs(x))**2/(x@x) if x@x else 0
for t in (0.,1.):
    T=t*S
    H=D.T@D-T.T@T
    b,d=D@V.ravel(),T@V.ravel()
    w,U=np.linalg.eigh(H)
    for x,u in zip(w,U.T):
        if x<1e-8:continue
        X,Y=D@u,T@u
        m=b@X-d@Y
        assert abs(m-x*u@V.ravel())<1e-10
        assert m*m<=2*max(abs(b))**2*count(X)*(x+Y@Y)+2*max(abs(d))**2*count(Y)*(Y@Y)+1e-10
print('contact and affine identities passed, positive eigenvalues only')

# sample the covariance by exact discrete Fourier inversion on tori
I=8*pi/exp(1)*sum(1/(factorial(j)*j**3)for j in range(1,31,2))
print('continuum integral',I,'relaxed coefficient',I/(12*pi))
M=96
g=4*np.sin(np.pi*np.arange(M)/M)**2
lap=g[:,None,None]+g[None,:,None]+g[None,None,:]
for a in (.25,.125,.0625,.03125,.015625):
    Z=np.fft.ifftn((a+lap)**(-2)).real
    K=Z/Z[0,0,0]
    assert K.min()>-1e-10 and K.max()<1.00000001
    assert abs(K.sum()*a*a*Z[0,0,0]-1)<1e-11
    print('a, scaled torus spectral height',a,float(a**1.5*np.sinh(K).sum()/exp(1)))
# diagonalize full vector+scalar blocks, compare the vertex to its prediction
a=.04
def vec(k):
    d=np.expm1(1j*k)
    s=np.vdot(d,d).real
    H=np.zeros((4,4),complex)
    H[0,0]=2*a*s
    H[1:,0]=a**1.5*d
    H[0,1:]=H[1:,0].conj()
    H[1:,1:]=(a*a+a*s)*np.eye(3)
    w,V=np.linalg.eigh(H)
    return w[0],V[:,0]*np.sign(V[0,0].real)
for t in (.02,.002,.0002):
    k=t*np.array([1,0,0]);q=t*np.array([.6,.8,0])
    u,U=vec(k);v,V=vec(q)
    base=a*np.vdot(np.expm1(1j*q),np.expm1(1j*k))*V[0].conjugate()*U[0]
    shift=20*a*a*np.vdot(V[1:],U[1:])
    ratio=abs((base+shift)/base)**2
    print('k, dispersion ratio, loaded/relaxed vertex squared',t,float(u/(a*t*t)),float(ratio))
assert abs(ratio-441)<.001
assert abs(u/(a*t*t)-1)<1.01e-6
nodes,weights=np.polynomial.legendre.leggauss(12)
assert abs(2*pi*sum(weights*nodes**2)-4*pi/3)<1e-13
