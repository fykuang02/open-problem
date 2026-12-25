"""Small open chains. Test the two time integrals, the resolvent and the scaling identity."""
import numpy as np
from scipy.special import gamma
from scipy.integrate import quad
Dlt=2.
eta=np.arccosh(Dlt)
D=4*np.sinh(eta)/(3*np.pi)*sum(n/np.sinh(n*eta) for n in range(1,70))
c=np.sqrt(D/(4*np.pi))
assert abs(c*gamma(1.5)/2-np.sqrt(D)/8)<1e-13
print("D(2) truncated %.9f  variance coefficient %.9f  resolvent coefficient %.9f"%(D,c,np.sqrt(D)/8))
for L in (2,3,4):
    d=4**L
    H=np.zeros((d,d))
    Q=np.zeros(d)
    for b in range(d):
        Q[b]=(b>>L).bit_count()-L/2
        for i in range(2*L-1):
            flip=(b>>i ^ b>>(i+1))&1
            H[b,b]+=Dlt*(1-2*flip)/4
            if flip:H[b^(3<<i),b]+=.5
    E,U=np.linalg.eigh(H)
    w=E[:,None]-E[None,:]
    q=U.T@(Q[:,None]*U)
    mass=(w*q)**2/d
    assert abs(mass.sum()-.125)<1e-12
    s=.8
    resolvent=(mass*(s*s/(s*s+w*w))).sum()
    def V(t):return (4*np.sin(w*t/2)**2*q*q).sum()/d
    integral=quad(lambda t:s**3/2*np.exp(-s*t)*V(t),0,70,epsabs=1e-11,limit=300)[0]
    assert abs(integral-resolvent)<1e-9
    bound=8/s**2*resolvent
    assert V(1/s)<=bound
    print('L',L,'resolvent %.10f  V(1/s) %.10f  bound %.10f'%(resolvent,V(1/s),bound))

# Periodic test of the momentum inequalities. The size-limit proof uses the line.
N=6
d=2**N
bits=np.arange(d)
H=np.zeros((d,d))
jj=[];zz=[]
for i in range(N):
    j=(i+1)%N
    m=((bits>>i)&1)-.5
    flip=((bits>>i)^(bits>>j))&1
    H[bits,bits]+=Dlt*(1-2*flip)/4
    A=np.zeros_like(H)
    A[bits^((1<<i)+(1<<j)),bits]=flip/2
    H+=A
    jj.append(1j*(m[:,None]-m[None,:])*A)
    zz.append(np.diag(m))
E,U=np.linalg.eigh(H)
w=E[:,None]-E[None,:]
def integ(t):
    return t*np.exp(.5j*t*w)*np.sinc(.5*t*w/np.pi)
def sq(A):
    return np.vdot(A,A).real/d
t=4.3
B=[]
for k in 2*np.pi*np.arange(N)/N:
    def mode(terms):
        phases=np.exp(1j*k*np.arange(N))/np.sqrt(N)
        return U.T@np.einsum('i,ijk->jk',phases,terms)@U
    J=mode(jj)
    density=mode(zz)
    assert abs(sq(J)-.125)<1e-12
    b=sq(integ(t)*J)
    assert b<=t*t/8+1e-12
    assert abs((2-2*np.cos(k))*b-sq(np.expm1(1j*t*w)*density))<1e-11
    assert np.sqrt(b)<=3*np.sqrt(sq(integ(1.3)*J))+.4/np.sqrt(8)+1e-12
    B.append(b)
local=sq(integ(t)*(U.T@jj[0]@U))
assert abs(np.mean(B)-local)<1e-11
print("six-site Fourier check at t=4.3  B(0) %.8f  one-bond variance %.8f"%(B[0],local))
