"""Signed interval in the differentiated thermal Wick expansion."""
import numpy as np
from numpy import kron as K
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
cx=[K(X,I),K(Y,I)]
cy=[K(Z,X),K(Z,Y)]
B=[.73*Z+.34*X,.55*X-.14*Y]
O=K(np.eye(4),.6*Y+.7*Z)
A=[K(np.eye(4),b) for b in B]
def prop(H):
    e,U=np.linalg.eigh(H)
    return lambda t:(U*np.exp(-t*e))@U.conj().T
def H(u,sgn=1):
    return K(.42*K(Z,I)-.53*K(I,Z),I)+K(np.eye(4),.33*Y-.16*Z)+sgn*sum(
        K(u**.5*a+(1-u)**.5*b,c) for a,b,c in zip(cx,cy,B))
def ratio(u):
    g=prop(H(u))(beta)
    return np.trace(g@O)/np.trace(g)
for beta,u in [(1.2,.3),(2.3,.72)]:
    h=1e-5
    actual=(ratio(u+h)-ratio(u-h))/(2*h)
    g=prop(H(u))
    gm=prop(H(u,-1))
    N=np.trace(g(beta))
    D=O-ratio(u)*np.eye(8)
    z,w=np.polynomial.legendre.leggauss(18)
    approx=np.zeros(2,dtype=complex)
    for i,t in enumerate((z+1)*beta/2):
        for j,s in enumerate((z+1)*t/2):
            tau=t-s
            def kernel(e):
                r=prop(e*Z)
                return np.array([[np.trace(r(beta-tau)@a@r(tau)@b)/np.trace(r(beta))
                         for b in [X,Y]] for a in [X,Y]])
            d=kernel(.42)-kernel(-.53)
            T=sum(d[a,b]*A[b]@g(s)@D@g(beta-t)@A[a] for a in range(2) for b in range(2))
            approx+=w[i]*w[j]*t*beta/(4*N)*np.array([np.trace(T@f(tau)) for f in [gm,g]])
    assert abs(actual-approx[0])<1e-8
    assert abs(actual-approx[1])>1e-5
    print('beta',beta,'derivative %.7f signed %.7f unsigned %.7f'%(
        actual.real,approx[0].real,approx[1].real))
