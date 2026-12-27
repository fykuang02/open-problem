"""Independent finite generator, Walsh reduction, and fast interval tests."""
import numpy as np
from scipy.linalg import solve, expm, eigh
from math import sqrt
from scipy.integrate import quad

def coeff(q):
    M,R=(1+q)/2,(3+q)/(4*q)
    sm=sqrt(2)*(1-q)**2/4
    sr=(1/q-1)**2*(sqrt(2)/4+1/8)
    return 1/(M*R),(R/M*sm+M/R*sr)/(2*(M*R)**1.5)

def finite(L,q,kappa):
    J=1<<L
    i=np.arange(J)
    signs=1-2*((i[:,None]>>np.arange(L))&1)
    T=np.eye(J)[(i>>1)+((i&1)<<(L-1))]
    m=np.where(signs[:,0]>0,q,1.)
    c=np.minimum(m,T@m)
    right=c/m
    left=(T.T@c)/m
    N=L*np.eye(J)-sum(np.eye(J)[i^(1<<l)] for l in range(L))
    # Forward generator of environment seen from walker, direct jumps.
    G=T.T*right+T*left-np.diag(right+left)-kappa*N
    D1=T.T*right-T*left
    p=solve(np.ones_like(G)-G,np.ones(J))
    assert np.linalg.norm(G@p)<1e-10
    h=solve(np.ones_like(G)-G,D1@p)
    direct=.5*(right+left)@p+(D1@h).sum()
    # Orthonormal Walsh basis, away from the constant.
    U=np.ones((J,J))/sqrt(J)
    for x in range(1,J):
        U[:,x]=U[:,x&(x-1)]*signs[:,(x&-x).bit_length()-1]
    U=U[:,1:]
    n=np.sqrt([2*i.bit_count() for i in range(1,J)])
    assert np.linalg.norm(N@U-U*(n*n))<1e-9
    Tw=U.T@T@U
    M=((U.T*m)@U)*n[:,None]/n
    R=(U.T*(1/c))@U
    D=(Tw-np.eye(J-1))/(sqrt(kappa)*n)
    dD=Tw/(sqrt(kappa)*n)
    A=np.block([[M,D.T],[-D,R]])
    # Differentiate in ip at p=0.
    dA=np.block([[0*M,-dD.T],[-dD,0*R]])
    a=(m@U)/sqrt(J)
    r=((1/c)@U)/sqrt(J)
    rhs=np.zeros((2*len(n),2))
    rhs[:len(n),0]=-a*n
    rhs[len(n):,1]=-r
    y=solve(A,rhs)
    dy=solve(A,-dA@y)
    H11=m.mean()+(a/n)@y[:len(n),0]
    H22=(1/c).mean()+r@y[len(n):,1]
    dH21=r@dy[len(n):,0]
    schur=(1-sqrt(kappa)*dH21)/(H11*H22)
    assert abs(schur-direct)<5e-11
    return direct,schur

for q in [.15,.6,.95]:
    D,K=coeff(q)
    print('q, Dq, sqrt coefficient:',q,format(D,'.8f'),format(K,'.8f'))
    M,R=(1+q)/2,(3+q)/(4*q)
    eps=.0001
    def integ(n,P):
        # x = tan(theta/2)/eps, integrate positive frequencies twice
        def f(x):
            a=(eps*x)**2
            return 2*P((1-a)/(1+a))/(np.pi*(M*R*(1+a)+4*x*x/n))
        return quad(f,0,np.inf,epsabs=2.e-11,limit=350)[0]
    dm=R*(1-q)**2/4*integ(2,lambda z:1.)
    dr=M*(1/q-1)**2/16*(integ(2,lambda z:2+2*z)+integ(4,lambda z:1.))
    assert abs(D*(dm/M+dr/R)/K-1)<.001
    for k in [.005,.25,20.]:
        a,h=finite(6,q,k)
        print('L=6 kappa, generator, mixed:',k,format(a,'.9f'),format(h,'.9f'))
# Low interval, reflecting boundaries. Compare the projection recipe with
# success probability under prescribed successive neighbor raises.
def walk(n,t):
    Q=np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)
    Q=Q-np.diag(Q.sum(axis=1))
    return expm(t*Q)
for rate in (0.,1.,20.,200.):
    pr=walk(3,.37*rate)[1,1]*walk(2,.44*rate)[0,0]
    assert pr>=1/6-1e-12
    print('fast rate, two-raise conditional success',rate,format(pr,'.9f'))
assert abs(pr-1/6)<1.e-10
