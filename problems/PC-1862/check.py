"""Check geometric derivatives and the single-image estimator on a spring chain."""
import numpy as np
import sympy as sp
x,y,a=sp.symbols("x y a",positive=True)
v=sp.Function("v")
r=sp.sqrt((x+a*y)**2+y*y)
R=r.subs(a,0)
got=sp.diff(v(r),a,2).subs(a,0)
target=y*y*((sp.diff(v(x),x).subs(x,R))/R +
           x*x/R**2*(sp.diff(v(x),x,2).subs(x,R)-sp.diff(v(x),x).subs(x,R)/R))
assert sp.simplify(got-target)==0
print("pair shear curvature verified")

rng = np.random.default_rng(1862)
N=24
edges=np.eye(N)-np.roll(np.eye(N),1,axis=1)
K=edges.T@np.diag(rng.uniform(.2,1.2,N))@edges + np.diag(rng.uniform(.1,.4,N))
lam,U=np.linalg.eigh(K)
T=1.7
for g in (-2.,0.,1.):
    for t in lam:
        S=T/t*np.array([[1+g*g/(2*t*t), g/(2*t)],[g/(2*t),1.]])
        L=np.array([[-t,g],[0.,-t]])
        assert np.linalg.norm(L@S+S@L.T+2*T*np.eye(2)) < 1e-11
    z=rng.normal(size=(50000,N))
    y=z*np.sqrt(T/lam)
    x=g*y/(2*lam)+np.sqrt(T/lam*(1+g*g/(4*lam**2)))*rng.normal(size=z.shape)
    estimates=2*np.sum(x*y*lam**2,axis=1)/np.sum(y*y*lam,axis=1)
    risk=(4*np.mean(lam**2)+g*g)/(N-2)
    mse=np.mean((estimates-g)**2)
    assert abs(mse/risk-1)<.04
    assert abs(np.mean(estimates)-g)<.02
    print("g %.1f observed MSE %.6f theory %.6f"%(g,mse,risk))
