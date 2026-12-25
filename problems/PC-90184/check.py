"""Small equilibrium, path and reversible-kernel checks. NumPy only."""
import numpy as np

D = np.array([1., 3.])
q = 0.125
a = q*np.array([[-1,-1],[-1,1],[1,-1],[1,1]])
J = (np.ones((4,4))-np.eye(4))/16
for i in (0,2):
    J[i,i+1] += (D[1]-1)/8
    J[i+1,i] = J[i,i+1]
Q = 4*(J-np.diag(J.sum(1)))
assert np.allclose(Q@a, -a*D)
print("anchor equilibrium at rate ratio 3 passed")


def path(z, d, m, eta, c, tau):
    pts = [z, z-eta*(D*z+tau*d)]
    for _ in range(1,m):
        u,v = pts[-2:]
        pts.append(v-eta*v*D+c*(v-u))
    X = np.array(pts)
    assert np.linalg.norm(X[-1]) < q/2
    w = c**(-np.arange(m,dtype=float))
    loads = (X[:-1]-X[1:])*w[:,None]/eta
    actual = (loads[1:]-loads[:-1])/w[1:,None]
    assert np.max(abs(actual-X[1:-1]*D)) < 1e-10
    assert np.allclose(loads[0], z*D+tau*d)
    # A monotone linear field with a skew component
    U = X@np.array([[2.,1.],[-1.,1.]])
    work = np.sum(loads*(U[:-1]-U[1:]))
    expected = ((D*z+tau*d)@U[0]+
                np.sum(X[1:-1]*D*U[1:-1]*w[1:,None])-loads[-1]@U[-1])
    assert work >= 0 and abs(work-expected) < 1e-10*w[-1]
    return X


for d in np.vstack([np.eye(2),-np.eye(2)]):
    # Tilted strip |v-u|<=.45 with |u|<=1. Orbit of (.9,.9)
    # lies in it since max_s (s-s^3)=2/(3 sqrt(3)) for 0<=s<=1.
    for m in (120,240,480):
        z = np.array([.9,.9])*(1-12/m)
        X = path(z,d,m,2./m,.5,1.)
        assert np.max(abs(X[:,1]-X[:,0])) < .45
        assert np.max(abs(X[:,0])) < 1
        Y = z*np.exp((-4*np.arange(m+1)/m)[:,None]*D)
        assert np.max(abs(Y-X)) < 16/m
    X = path(np.ones(2),d,20,.2,.01,.02)
    assert np.max(abs(X[1:])) < 1
print("16 paths passed (signed loads, geometric weights, endpoint, confinement)")

eig, vec = np.linalg.eigh(Q)
for h in (.01, .001, .0001):
    t = np.sqrt(h)
    P = (vec*np.exp(t*eig))@vec.T
    assert np.allclose(P@a,a*np.exp(-t*D))
    Z = a+h*np.array([[0,1],[1,0],[0,-1],[-1,0]])
    U = Z@np.array([[2.,1.],[-1.,1.]])
    M = np.linalg.norm(U,axis=1).max()
    paired = np.sum((Z-P@Z)*U)/4
    rounded = np.sum((a-P@a)*U)/4
    assert paired >= 0 and abs(paired-rounded) <= 2*h*M
print("three semigroup and rounding tests passed")
