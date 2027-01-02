"""Dilute anti-plane lattice. Uses NumPy, no fitting data."""
import numpy as np
from math import pi
def nodes(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)/2,w/2
def W0(n):
    # Integrate q3 first, then fold the positive quadrant onto a triangle.
    x,w=nodes(n)
    y=x[:,None]
    a=4*(np.sin(pi*y/2)**2+np.sin(pi*y*x/2)**2)
    return 2*np.sum(w[:,None]*w*y/np.sqrt(a*(a+4)))
def matched(H):
    y,w=nodes(100)
    def mom(k):
        return 5*np.dot(w,y**(2*k)/(1+3*H*y*y)**2)
    coeff=np.linalg.solve([[mom(i+j) for i in range(3)]for j in range(3)],
                          [-mom(j+3) for j in range(3)])
    t=np.sort(np.roots([1,*coeff[::-1]]))
    assert np.isrealobj(t) and 0<t[0]<t[-1]<1
    p=np.linalg.solve([t**k for k in range(3)],[mom(k) for k in range(3)])
    p*=t*t*(1+3*H*t)**2
    assert np.min(p)>0
    err=0.
    for i in range(3):
        for j in range(3-i):
            def f(s):return 1/((H*s)**i*(1/3+H*s)**j)
            ex=5*np.dot(w,y**4*f(y*y))
            err=max(err,abs(np.dot(p,f(t))/ex-1))
    assert err<1e-10
    return H*t,p,err
def hsoft(z,H):
    v=z/H
    a=np.sqrt(v)
    return 5/H*(1/3+v+v*v*(np.log((1-a)/(1+a))+1j*pi)/(2*a))
def direct(z,H):
    # Independent integration splitting the pole region by an arctangent.
    u,w=nodes(100)
    lo=z.real/2
    hi=z.real*1.5
    def plain(a,b):
        y=a+(b-a)*u
        return (b-a)*np.dot(w,y**1.5*z.imag/abs(y-z)**2)
    a,b=np.arctan((np.array([lo,hi])-z.real)/z.imag)
    I=(b-a)*np.dot(w,(z.real+z.imag*np.tan(a+(b-a)*u))**1.5)
    for l,r in ((0.,lo),(hi,H)):
        v=l
        while v<r:
            t=min(2*v,r) if v else r
            I+=plain(v,t)
            v=t
    return I*2.5/H**2.5
def finite(n):
    # Solve an actual one-bond softened torus, in the mean-zero space.
    x=np.arange(n)
    D=np.zeros((n,n))
    D[x,x]=-1
    D[x,(x+1)%n]=1
    Q=D.T@D
    I=np.eye(n)
    L=np.kron(Q,np.kron(I,I))+np.kron(I,np.kron(Q,I))+np.kron(I,np.kron(I,Q))
    b=np.zeros(n**3)
    b[0],b[1]=-1,1
    h=.05
    k=1/(h+1/3)
    A=L-np.outer(b,b)*k+1/n**3
    assert np.linalg.eigvalsh(A)[0]>0
    y=np.linalg.solve(A,k*b)
    tau=k*(1+b@y)
    assert abs(tau-1/(h+1/(3*n**3)))<1e-10
    z=.21+.017j
    R=L-z*z*np.eye(n**3)
    r=np.linalg.solve(R,b)
    t=np.linalg.solve(A-z*z*np.eye(n**3),b)
    assert np.linalg.norm(t-r/(1-k*(b@r)))<1e-9
    print('n, finite static relaxation',n,round(tau,9))
for n in (4,6): finite(n)
A=W0(64)/3
B=1/(12*pi)
assert abs(3*A-W0(32))<1e-12
print('A, B',A,B)
for H in (1/6,1/3,2/3,4/3):
    atoms,p,err=matched(H)
    hard=5*B/H**2
    soft=hard+pi*(5/2)*A**1.5/H**2.5
    print('H, atomic margins and weights',H,atoms.round(6),p.round(6))
    print('moment relative error, gapped and soft predictions',err,hard,soft)
    for w in (.1,.025,.00625):
        # Leading local Green jet. Not a full finite-frequency Green function.
        z=A*w*w+1j*B*w**3
        g=np.dot(p,1/(atoms-z)).imag/w**3
        s=hsoft(z,H).imag/w**3
        if w==.1:
            assert abs(s-direct(z,H)/w**3)<1e-6*soft
        print('w, ratios to predicted coefficients',w,round(g/hard,7),round(s/soft,7))
    assert abs(g/hard-1)<.002 and abs(s/soft-1)<.002
