"""Tests for the kinetic reduction of the rotating triple gas."""
import numpy as np
from scipy.special import roots_hermitenorm, eval_hermitenorm, factorial
from scipy.integrate import quad
from scipy.linalg import expm

def rotation(a):
    J = np.ones((3,3))/3
    A = np.array([[0,-1,1],[1,0,-1],[-1,1,0]])/np.sqrt(3)
    return J + np.cos(a)*(np.eye(3)-J) + np.sin(a)*A

def H(n,v):
    return eval_hermitenorm(n,v)/np.sqrt(factorial(n))

x,w = roots_hermitenorm(10)
w /= np.sqrt(2*np.pi)
v = np.stack(np.meshgrid(x,x,x,indexing="ij"),axis=-1)
v2 = np.einsum("...i,...i->...",v,v)
K = quad(lambda r: 2*(2-r)*(2/3),0,1)[0]
assert abs(K/2-1)<1e-13

for name,angles,D in [
    ("uniform",np.arange(24)*np.pi/12,4.5),
    ("half-turn",[np.pi],2.25)
]:
    Rs = np.stack([rotation(a) for a in angles])
    vp = np.einsum("aij,...j->a...i",Rs,v)
    assert np.max(abs(vp.sum(axis=-1)-v.sum(axis=-1)))<1e-13
    assert np.max(abs((vp**2).sum(axis=-1)-v2))<1e-12
    size = 36
    lam = np.array([1-(Rs[:,:,0]**n).sum(axis=1).mean() for n in range(size)])
    lam[0] = 0
    for n in range(8):
        delta = H(n,vp).sum(axis=-1).mean(axis=0)-H(n,v).sum(axis=-1)
        drift = np.einsum("ijk,j,k->i",delta,w,w)
        assert np.max(abs(drift+lam[n]*H(n,x)))<2e-11
        if n==3:
            A2 = np.einsum("ijk,i,j,k->",delta**2,w,w,w)
            A12 = np.einsum("ijk,k->ij",delta,w)
            B2 = np.einsum("ij,i,j->",A12**2,w,w)
            assert abs(A2-3*lam[n]*(1-np.cos(3*np.array(angles)).mean()))<1e-12
            noise2 = (4/3)*A2/6 + (56/27)*B2/2
            assert noise2 > 0.25
            print("%s rate3 %.9f residual_variance %.9f"%(name,lam[n],noise2))
    assert abs(1/lam[3]-D)<1e-12
    lam[:3] = 0
    V = np.diag(np.sqrt(np.arange(1,size)),1)
    V += V.T.copy()
    Q = -np.diag(lam)
    for sign in [-1,1]:
        c = sign*np.sqrt(3)
        r = np.zeros(size)
        r[:3] = [1/np.sqrt(6),sign/np.sqrt(2),1/np.sqrt(3)]
        M = V-c*np.eye(size)
        b = np.zeros(size)
        b[3] = D
        b[:3] = np.linalg.pinv(M[:3,:3])@(D*r-M@b)[:3]
        d = np.zeros(size)
        d[3:] = (M@b-D*r)[3:]/lam[3:]
        assert np.linalg.norm(Q@b+M@r)<1e-11
        assert np.linalg.norm(Q@d+M@b-D*r)<1e-11
        errors = []
        for q in (0.04,0.02,0.01,0.005):
            s = 1/(D*q*q)
            z = r @ expm((Q+1j*q*M)*s) @ r
            errors.append(abs(z-np.exp(-1)))
        assert errors[-1] < 0.02 and np.max(np.diff(errors))<0
    print("D %.8g  comoving errors"%D," ".join("%.6f"%e for e in errors))
print("Conservation, projected collision drift, polynomial residual and kinetic checks passed.")
