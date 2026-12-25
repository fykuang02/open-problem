"""Independent local current, angular variance and soliton checks."""
from numpy.polynomial.legendre import leggauss
import numpy as np
def sol(j,u,r,t):
    v=r*u
    c,b=np.cosh(u),np.sinh(u)
    d=c-np.cos(v)
    y=j-0.5
    x=u*y-t*b*np.sin(v)
    a=-v*y+t*(1-c*np.cos(v))
    f=c+b*np.tanh(x)
    pref=b/d/np.cosh(x+u)
    return np.column_stack((pref*(np.cos(a)*f-np.cos(v-a)),
                            pref*(-np.sin(a)*f-np.sin(v-a)),
                            1-b*pref/np.cosh(x)))
def flow(s,lam):
    a=lam+1/(1+(s[1:]*s[:-1]).sum(axis=1))
    f=a[:,None]*np.diff(s,axis=0)
    return np.cross(s[1:-1],np.diff(f,axis=0))


def j_and_rate(s,lam):
    x=1+(s[1:]*s[:-1]).sum(axis=1)
    a=1/x+lam
    triple=(s[:-2]*np.cross(s[1:-1],s[2:])).sum(axis=1)
    z=(s[:-2]*s[2:]).sum(axis=1)
    X,Y=x[:-1],x[1:]
    ratio=triple**2/(X*Y)
    f=(1/X-1/Y)*((1+lam*X)*(1+lam*Y)*(1+lam*(1+z))
          -lam*(2+lam*(X+Y))*ratio)
    return (a[:-1]*a[1:]*triple).sum(),f.sum()


def hflow(s,lam):
    g=np.zeros_like(s)
    x=1+(s[1:]*s[:-1]).sum(axis=1)
    c=np.cross(s[:-1],s[1:])*(1/x+lam)[:,None]
    g[:-1]+=c
    g[1:]-=c
    return g


rng=np.random.default_rng(8268)
for lam in (0,0.03,0.5,1.25):
    for _ in range(80):
        s=rng.normal(size=(27,3))
        s/=np.linalg.norm(s,axis=1)[:,None]
        current,rate=j_and_rate(s,lam)
        observed=j_and_rate(s+1e-20j*hflow(s,lam),lam)[0].imag/1e-20
        assert abs(observed-rate)<1e-8*(1+abs(rate))
print("320 open-chain total-current derivative identities passed.")


def quadrature(lam,n):
    t,w=leggauss(n)
    y=1+t
    Z=w@(y*np.exp(lam*y))
    p=w*y*np.exp(lam*y)/Z
    A=1+2*lam*t
    B=lam*(2+lam*y)*(2-y)
    var=p@((A-p@A)**2+B**2/2)
    # Average the original one-small-bond expression independently.
    phi=2*np.pi*np.arange(37)/37
    b=(1+lam*y[:,None])*(1+lam*(2-y[:,None]))-2*B[:,None]*np.sin(phi)**2
    assert np.max(abs(b.mean(axis=1)-A)) < 1e-13
    assert abs(p@np.mean((b-p@A)**2,axis=1)-var)<1e-13
    C=(p@((1/y+lam)**2*y*(2-y)))**2/2
    return np.array([2*var/Z,C])


print("lambda, coefficient of t^2 log(1/|t|), coefficient / lambda^2, static variance density")
for lam in (0.001,0.01,0.1,0.5,1):
    c,var=quadrature(lam,96)
    assert np.max(abs(np.array([c,var])-quadrature(lam,48))) < 1e-12
    print(f"{lam:6.3f} {c:.10f} {c/lam**2:.9f} {var:.9f}")


print("r, u, maximum vacuum residual / u^4 at lambda=0.5")
for r in (0,0.63):
    for u in (.25,.125,.0625,.03125):
        j=np.arange(-int(14/u),int(14/u)+1)
        s=sol(j,u,r,0)
        v=sol(j,u,r,1e-16j).imag[1:-1]/1e-16
        assert np.max(abs((s*s).sum(axis=1)-1)) < 1e-11
        assert np.max(abs(v-flow(s,0))) < 1e-11
        err=np.max(np.linalg.norm(flow(s,.5)-2*v,axis=1))
        print(f"{r:4.2f} {u:.5f} {err/u**4:.8f}")
print("These checks concern local formulas, not long-time relaxation.")
