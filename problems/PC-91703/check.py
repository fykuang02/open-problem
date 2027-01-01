"""Deterministic finite checks for phase-space encodings. Requires NumPy."""
from math import pi,sqrt
from fractions import Fraction as F
import numpy as np

rng=np.random.default_rng(91703)
cases=0
for m in range(1,9):
    d=2*m-2
    A=20*sqrt(d+1)
    J=np.kron(np.eye(m),np.array([[0,1],[-1,0]]))
    for delta in (0,1):
        K=d+delta
        if not K: continue
        for s in (0.5,4.0,63.5):
            for L in (4,16,256):
                a=float(rng.uniform(0,L))
                b=rng.uniform(0,L,K)
                def covariance(alpha):
                    S=np.eye(2*m)
                    S[-1,-2]=4*pi*alpha
                    B=np.zeros((2*m,d))
                    B[:d]=A*L*np.eye(d)
                    B[-1]=2*pi*b[:d]
                    assert np.allclose(S@J@S.T,J)
                    return s*(S@S.T)+B@B.T
                V=covariance(a)
                assert np.linalg.eigvalsh(V+1j*s*J)[0]>=-1e-11*np.linalg.norm(V)
                mean=np.zeros(2*m)
                if delta: mean[-1]=2*pi*b[-1]
                energy=(np.trace(V)+mean@mean-m)/2
                assert energy<=L*L*(m*s+8*pi*pi*s+d*A*A/2+2*pi*pi*K)
                readout=np.r_[-2*pi*b[:d]/(A*L),-4*pi*a,1]
                v=s+(2*pi)**2*(s+0.5)*np.dot(b[:d],b[:d])/(A*L)**2
                assert v<=2*s
                heterodyne=np.diag(np.r_[np.full(d,0.5),0.,0.])
                for gap in (0,2,3):
                    obs=readout@(covariance(a+gap)+heterodyne)@readout
                    assert np.isclose(obs,v+16*pi*pi*s*gap**2,rtol=2e-8)
                X=rng.normal(size=(K,d))
                if delta: X=np.column_stack((X,np.ones(K)))
                assert abs(np.linalg.det(X))>1e-9
                h=2.0
                w,u=rng.normal(size=(2,K))
                T=np.zeros((K+1,K+1))
                T[:K,:K]=h*X
                T[:K,-1]=2*h*(w+u)
                T[-1,-1]=h*h
                assert np.isclose(np.linalg.det(T),h**(K+2)*np.linalg.det(X))
                xi=rng.normal(size=K)
                def phase(t):
                    q=h*t+w+u
                    return a*(q@q)+q@(X@b)
                assert np.isclose(phase(xi)-phase(0),np.r_[xi,xi@xi]@T@np.r_[b,a])
                cases+=1
        cp=F(K+2,2)
        for depth in range(1,8):
            prev=F(1,(2*(K+2))**(depth-1))
            curr=F(1,(2*(K+2))**depth)
            assert prev/(2*cp)-prev/(4*cp)==curr
assert 7/9-6/(8*pi*sqrt(2*pi))>0.5
print("thermal phase-space cases",cases)
print("three sensor comparisons per case",3*cases)
print("event gap lower bound (rounded)",round(7/9-6/(8*pi*sqrt(2*pi)),6))
print("rank, shear, energy, affine phase, determinant, depth exponents checked")
