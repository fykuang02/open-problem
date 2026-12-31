"""Finite-dimensional first-moment analogue of (1), beta=gamma=1."""
import numpy as np

# D embeds the two configuration coordinates into R^3.
# P projects onto e1 and a tilted vector in span(e2,e3).
# D^T j=0, D rho + (I+alpha P) j=e3.
D = np.eye(3)[:, :2]
def solve(alpha, tilt):
    v = np.array([0., np.cos(tilt), np.sin(tilt)])
    P = np.diag([1.,0.,0.])+np.outer(v,v)
    G = np.eye(3)+alpha*P
    A = np.block([[G,D],[D.T,np.zeros((2,2))]])
    b = np.array([0.,0.,1.,0.,0.])
    sol = np.linalg.solve(A,b)
    if np.max(np.abs(A@sol-b)) > 1e-8:
        raise ValueError("residual")
    x = np.linalg.norm(sol[3:])/np.sqrt(alpha)
    exact = np.sqrt(alpha)*abs(np.sin(tilt)*np.cos(tilt))/(1+alpha*np.sin(tilt)**2)
    if abs(x-exact)>1e-9 or sol[3] != 0:
        raise ValueError("moment identity")
    return x
print("alpha   fixed tilt    varying tilt    (scaled norms)")
for a in [100,10000,1000000,100000000]:
    print(a, "%.8f"%solve(a,0.2),"%.8f"%solve(a,1/np.sqrt(a)))
print("PASS constrained moment systems")
