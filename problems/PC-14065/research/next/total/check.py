"""Exact-time finite periodic checks of the separated increment in (2) and block summation."""
from math import sqrt
import numpy as np

P = np.array([[0.,1.],[1.,0.]])/2
Q = np.array([[0.,-1.j],[1.j,0.]])/2
Z = np.diag([.5,-.5])
def spin(a,i,n):
    return np.kron(np.kron(np.eye(2**i),a),np.eye(2**(n-1-i)))
def jordan(a,b):
    return (a@b+b@a)/2
def check(n,l,gap):
    d=2**n
    X,Y,S = [np.array([spin(a,i,n) for i in range(n)]) for a in (P,Q,Z)]
    nxt=lambda v:np.roll(v,-1,axis=0)
    H=sum(sum(x@nxt(x)) for x in (X,Y,S))
    Jx,Jy,Jz=[a@nxt(b)-b@nxt(a) for a,b in ((Y,S),(S,X),(X,Y))]
    E,V=np.linalg.eigh(H)
    adj=V.conj().T
    omega=E[:,None]-E[None,:]
    def norm(a):
        return np.linalg.norm(a)/sqrt(n*d)
    weights=np.convolve(np.ones(l)/l,np.ones(l)/l)
    def smooth(x):
        return sum(w*np.roll(x,-a,axis=0) for a,w in enumerate(weights))
    shifted=lambda x: (np.roll(x,-gap,axis=0)+np.roll(x,gap,axis=0))/2
    coeff=lambda r:np.sign(r)-sum(wa*wb*(np.sign(r+a-b-gap)+np.sign(r+a-b+gap))/2
        for a,wa in enumerate(weights) for b,wb in enumerate(weights))
    A=sum(coeff(r)*sum(jordan(X,np.roll(Y,-r,axis=0))) for r in range(-gap-2*l,gap+2*l+1))
    if n>=gap+2*l+1:
        assert abs(np.vdot(sum(Jz),A)/(d*n)-coeff(1)/8)<1e-13
    assert norm(1j*(H@A-A@H)-sum(jordan(smooth(Jx),shifted(smooth(Y+nxt(Y))))
                  -jordan(smooth(X+nxt(X)),shifted(smooth(Jy)))))<1e-12
    worst=0.
    for t in (0.125,1.,4.375):
        evolve=lambda a: V@((adj@a@V)*np.exp(1j*t*omega))@adj
        integral=lambda a: V@((adj@a@V)*(t*np.exp(1j*t*omega/2)*np.sinc(t*omega/(2*np.pi))))@adj
        assert norm(evolve(S)-S-(np.roll(integral(Jz),1,axis=0)-integral(Jz)))<1e-12
        rhs=sum(jordan(integral(smooth(Jx)),evolve(shifted(smooth(Y+nxt(Y)))))
             -jordan(smooth(X+nxt(X)),integral(shifted(smooth(Jy)))))
        worst=max(worst,norm(evolve(A)-A-rhs))
        y=integral(sum(Jz))
        # Invariance moves the backward increment onto the forward sum.
        Eback=V@((adj@A@V)*np.exp(-1j*t*omega))@adj - A
        yq=y.copy()
        rhs2=0j
        for _ in range(1,11):
            rhs2+=np.vdot(yq,Eback)
            yq=evolve(yq)+y
        lhs2=np.vdot(yq,A)-11*np.vdot(y,A)
        assert abs((lhs2-rhs2)/(11*n*d))<1e-12
    assert worst<1e-12
    print(f'N={n} l={l} gap={gap}: derivative, continuity and 3 increments passed, max residual {worst:.3e}')
if __name__=='__main__':
    gamma=(3-sqrt(3))/2
    theta=sqrt(3)-1
    assert abs(gamma+theta/2-1)<1e-13
    assert abs(gamma*(1+theta)-1.5*theta)<1e-13
    assert theta*gamma>1/3
    print(f'window power=1.2, two-scale power={2*gamma:.12f}, theta={theta:.12f}')
    for n,l,gap in ((5,1,2),(6,2,3),(7,2,5),(6,2,7)):
        check(n,l,gap)
    print('11-block rearrangement passed for all sizes and times')
