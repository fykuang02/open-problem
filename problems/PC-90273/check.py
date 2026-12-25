"""Offline finite identities for complex comparison weights. Python + NumPy."""
import numpy as np


def pairs(v,j):
    return v[(j-1)%2:len(v)-((j-1)%2)].reshape((-1,2))


def layer(v,partner,j,e):
    out=v.copy()
    z=pairs(partner,j).mean(axis=1)
    x,y=pairs(v,j).T
    a=(x+y)/2
    pairs(out,j)[:]=(a+e*z*(x-y)**2/(4*(1-e*z*a)))[:,None]
    return out


def profile(t,L):
    e=t*t
    n=4*L+4
    p0=np.array([1.]*(n//2)+[0.]*(n//2),dtype=complex)
    a=np.array([p0]*(2*L+1))
    for step in range(120):
        b=a.copy()
        for j in range(1,L+1):
            b[L-j+1]=layer(a[L-j],a[L+j],j,e)
            b[L+j]=layer(a[L+j-1],a[L-j+1],j,e)
        if np.max(abs(a-b))<2.e-14:
            break
        a=b
    else:
        raise AssertionError('fixed point did not converge')
    p,u=a[L::-1],a[L:]
    q=p/(1-e*u*p)
    d=1-e*u
    for j in range(1,L+1):
        m=pairs(d[j-1],j).mean(axis=1)
        x=pairs(d[j-1],j)[:,0]-m
        h=pairs(q[j],j).mean(axis=1)
        z=pairs(p[j-1],j)[:,0]
        assert np.max(abs(pairs(d[j],j)[:,0]-m+x*x*z/(1-(1-m)*z)))<1.e-11
        dff=pairs(d[j-1]-d[j],j)
        assert np.max(abs(pairs(q[j-1],j)-h[:,None]/(1+dff*h[:,None])))<1.e-11
    for w in (0,t/2,t):
        g=2*q[0]/(1+np.sqrt(1+4*w*w*q[0]**2))
        d1=2*w*g/(1+w*w*g*g)
        assert np.max(abs((d1+1)/(1+w*g)**2+(d1-1)/(1-w*g)**2))<1.e-11
        assert np.max(abs(g*((d1+1)/(1+w*g)+(d1-1)/(1-w*g))-d1*g))<1.e-11
        if w==t:
            assert np.max(abs(d[0]+t*t*g-1))<1.e-11
    return d[0],q[0]


def real_form(W):
    return np.kron(W.real,np.eye(2))+np.kron(W.imag,[[0,-1],[1,0]])


def test(t,L):
    d,q=profile(t,L)
    n=len(d)
    k=n//2
    rng=np.random.default_rng(7+L)
    W=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0][:k]
    V=real_form(W)
    K=W.conj().T@np.linalg.inv((W*d)@W.conj().T)@W
    G=V.T@np.linalg.inv((V*d.repeat(2))@V.T)@V
    for i in range(n):
        assert np.max(abs(G[2*i:2*i+2,2*i:2*i+2]-K[i,i]*np.eye(2)))<1.e-12
    off=np.abs(K-np.diag(np.diag(K)))**2
    blocks=np.linalg.norm(G.reshape(n,2,n,2),axis=(1,3))**2
    assert np.max(abs(blocks-np.diag(np.diag(blocks))-off-off.T))<1.e-12
    theta=np.exp(2j*np.pi*np.arange(n)/n)
    C=(W*theta)@W.T
    T=real_form(np.diag(theta))*np.tile([1.,-1.],n)
    lhs=np.linalg.det(np.eye(2*k)+t*(V@T@V.T))
    rhs=np.linalg.det(np.eye(k)-t*t*(C@C.conj().T))
    assert abs(lhs-rhs)<1.e-11
    X=np.eye(k)-C@C.conj().T
    # Coefficient extraction using a small contour in a = sinh^2(2s).
    r=.28
    z=r*np.exp(2j*np.pi*np.arange(64)/64)
    w=np.linalg.eigvalsh(X)
    f=np.log(1+z[:,None]*w).sum(axis=1)
    for j in range(1,6):
        assert abs(np.mean(f/z**j)-(-1)**(j+1)*np.trace(np.linalg.matrix_power(X,j))/j)<1.e-9


for L in (2,4,10):
    for t in (.1j,.1+.07j,-.09+.16j):
        test(t,L)
print('9 complex profile, phase, compression and determinant checks passed')
print('45 contour coefficients agree with direct traces through degree five')
