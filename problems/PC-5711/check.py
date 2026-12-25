"""Grid atom and photon cutoff. All commutators include the top-state correction."""
import numpy as np
from scipy.linalg import solve

def comm(a,b):
    return a@b-b@a

kappa=.9
eta=.71
U=.53
for photons in (4,6):
    a=np.kron(np.eye(2),np.diag(np.sqrt(np.arange(1,photons)),1))
    n=a.T@a
    eye=np.eye(len(n))
    X=np.kron(np.diag([-.6,.8]),np.eye(photons))
    B=X@X
    ha=np.kron(np.array([[.25,-1.],[-1.,-.25]]),np.eye(photons))
    H=ha+(1.7*eye+U*B)@n+eta*X@(a+a.T)

    def gen(o):
        return 1j*comm(H,o)+kappa*(2*a.T@o@a-n@o-o@n)
    def noise(o):
        return comm(a,o)
    space=np.eye(eye.size)
    L=np.stack([gen(v.reshape(n.shape)).ravel() for v in space],axis=1)
    eq=L.conj().T.copy()
    eq[0,:]=eye.ravel()
    rho=solve(eq,space[0]).reshape(n.shape)
    assert np.linalg.norm(L.conj().T@rho.ravel())<1e-10
    assert np.linalg.norm(rho-rho.conj().T)<1e-10
    assert np.min(np.linalg.eigvalsh(rho))>-1e-11
    def ip(p,q):
        return np.trace(rho@p.conj().T@q)
    m=ip(eye,n).real
    assert abs(2*kappa*m+2*eta*ip(X,a).imag)<1e-10
    assert m<=(np.linalg.norm(eta*X,ord=2)/kappa)**2
    z=X-ip(eye,X)*eye
    y=gen(z)
    w=gen(y)
    assert np.linalg.norm(noise(z))+np.linalg.norm(noise(y))<1.e-11
    assert np.linalg.norm(noise(w)-1j*(U*comm(B,y)@a+eta*comm(X,y)@comm(a,a.T)))<1e-10
    for o,der in ((z,y),(y,w)):
        q=o
        for _ in range(3):
            assert abs(ip(der,gen(q))+ip(o,gen(gen(q))))<1e-9
            q=gen(q)
    values=[]
    for o in (n-m*eye,w):
        c=kappa*ip(noise(o),noise(o)).real
        assert c>0 and abs(ip(o,gen(o)).real+c)<1e-10
        s=1e7
        v=solve(space-L/s,gen(o).ravel()).reshape(n.shape)
        assert abs(-ip(o,v).real/c-1)<1.e-4
        values.append(round(float(c),7))
    assert abs(kappa*m-values[0])<1.e-7
    print("photon levels",photons,"cusp coefficients",values)

# Local contact obstruction only. Symmetric trial germ at fixed center u:
# psi=exp(i*ell*u)*(1+m*g*abs(r)/2+c*r^2).
# Compute the jump of d_r(Y psi) by opposed one-sided differences.
m,g,k,u,ell=1.7,.8,1.3,.21,.43
psi0=np.exp(1j*ell*u)
def Ypsi(r):
    a,b=u+r/2,u-r/2
    fa,fb=-k*np.sin(k*a),-k*np.sin(k*b)
    cc=-.5*k*k*(np.cos(k*a)+np.cos(k*b))
    psi=psi0*(1+m*g*abs(r)/2+.3*r*r)
    dr=psi0*(m*g*np.sign(r)/2+.6*r)
    return -1j/m*(.5*(fa+fb)*1j*ell*psi+(fa-fb)*dr+cc*psi)
target=g*k*k/m*np.cos(k*u)*psi0
def singular(h):
    defect=(Ypsi(h)+Ypsi(-h)-2*Ypsi(0))/h-m*g*Ypsi(0)
    return -1j/m*defect
h=1.e-4
value=2*singular(h/2)-singular(h)
assert abs(value-target)<1.e-7 and abs(value)>.1
print("absolute contact delta coefficient (local test) %.6f"%abs(value))
