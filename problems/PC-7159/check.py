"""Finite algebra checks for the contact bound and commutator recursion."""
import numpy as np
import sympy as sp
from scipy.linalg import solve_continuous_lyapunov as lyap


def harmonic(n, T=1.6, gamma=.89):
    # Dot Z = (A-B) Z plus noise, Z=(q,p).
    d=np.diff(np.eye(n),axis=0)
    M=np.eye(n)+d.T@d
    I=np.eye(n)
    O=0*I
    A=np.block([[O,I],[-M,O]])
    H=np.block([[M,O],[O,I]])
    L,R=np.eye(2*n)[[n,-1]]
    B=A-gamma*(np.outer(L,L)+np.outer(R,R))
    # phi=Z'PZ/2, so L_T phi=gamma*(p_1^2-T).
    P=lyap(B.T,2*gamma*np.outer(L,L))
    P=(P+P.T)/2
    assert abs(L@P@L+R@P@R+1)<1e-9
    W=T*np.linalg.inv(H)
    a,b=L@P+L,R@P
    G=gamma/T*(a@W@a+b@W@b)
    # Independently differentiate the stationary covariance in T_L.
    C=lyap(B,-2*gamma*np.outer(L,L))
    G0=gamma*(1-L@C@L)
    assert abs(G-G0)+abs(G-gamma*(1+L@P@L))<2e-9
    assert 0<G<=gamma/(2*(1+gamma**2/2))+1e-10
    for idx,v,sign in [(0,a,1),(-1,b,-1)]:
        assert abs(np.r_[M[idx],np.zeros(n)]@W@v-sign*T*G)<1e-9
    # Z_i is a row acting on phase space, A^2 on it is right multiplication.
    rows=(P+H)[n:,:]
    Hess=A.T@P+P@A
    rec=[a]
    for i in range(n-1):
        c=M[i,i]*rec[i]+rec[i]@A@A-Hess[n+i]@A+Hess[i]
        if i>0:
            c-=rec[i-1]
        rec.append(c)
    assert np.max(abs(np.array(rec)-rows))<2e-8
    print("harmonic N=%2d  response %.8f   bound %.8f"%(n,G,gamma/(2+gamma**2)))


def nonlinear():
    n=3
    q=sp.symbols('q:3')
    p=sp.symbols('p:3')
    alpha=sp.Rational(1,3)
    V=sum(x*x/2 for x in q)
    k=[0]
    for l,r in zip(q,q[1:]):
        V+=(r-l)**2/2+alpha*(1-sp.cos(r-l))
        k.append(1+alpha*sp.cos(r-l))
    k.append(0)
    F=[V.diff(x) for x in q]
    def A(f):
        return sum(p[i]*f.diff(q[i])-F[i]*f.diff(p[i]) for i in range(n))
    f=p[0]**3*q[1]+q[0]*p[2]**2+p[1]*sp.cos(q[2])+p[2]*p[0]**2
    S=A(f)
    for i in range(n-1):
        z=f.diff(p[i])
        rhs=(1+k[i]+k[i+1])*z+A(A(z))-k[i]*f.diff(p[i-1])-A(S.diff(p[i]))+S.diff(q[i])
        assert sp.expand(rhs-k[i+1]*f.diff(p[i+1]))==0
    print("cosine spring N=3   exact differential recursion passed")


if __name__=="__main__":
    for n in (2,3,5,7,10):
        harmonic(n)
    nonlinear()
