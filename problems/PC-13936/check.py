"""BMFT Taylor coefficients for a quench from a condensate. No evolution solver."""
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.integrate import quad
from threadpoolctl import threadpool_limits
pi = np.pi

def fill(k, c, density):
    # Bessel expression using its hypergeometric series, avoiding overflow
    z = 4*density/c
    a = 2+2j*k/c
    part = val = np.ones_like(a)
    for m in range(1, 100):
        part = part*z/(m*(a+m-1))
        val = val+part
        if np.max(abs(part))<1.e-18:
            break
    assert m<99
    return 1/(1+k*k*(1+4*k*k/c**2)/(4*density**2*abs(val)**2))

def grid(m, cut):
    a, w = roots_legendre(m)
    x, wt = [], []
    p = [0.,np.arctan(cut),pi/2] if cut else [0.,pi/2]
    for l,u in zip(p,p[1:]):
        k = np.tan(.5*((u-l)*a+u+l))
        x.extend(k)
        wt.extend(.5*(u-l)*w*(1+k*k))
    return np.r_[-np.array(x)[::-1],x],np.r_[wt[::-1],wt]

def tba(m, cut, c, density, need_dress=False):
    k,w = grid(m,cut)
    n = fill(k,c,density)
    T = c/pi/(c**2+(k[:,None]-k)**2)
    R = np.eye(len(k))-T*(w*n)
    h,e = solve(R,np.stack((np.ones_like(k),2*k),axis=1)).T
    dr = solve(R,T) if need_dress else None
    return k,w,n,h,e/h,dr

def threshold(m,r,c,density):
    k,w,n,h,v,_=tba(m,None,c,density)
    def diff(x):
        row = c/pi/(c**2+(x-k)**2)*w*n*h
        return (2*x+row@v)/(1+sum(row))-r/2
    return brentq(diff,0.,10.+r)

def boxes(u,v,r):
    # integrals of translated initial boxes and of the two currents
    def J(x):
        return np.minimum(r,np.maximum(0.,x+v))+np.minimum(r,np.maximum(0.,x-v))
    def D(x):
        return J(x)-J(x+u-v)
    def B(x):
        return .5*(np.sign(x)-np.sign(x-r))
    ab = abs(u)
    mix = J(r-u)-J(-u)+J(r+u)-J(u)+2*np.where(2*ab<r,J(r-ab)-J(ab),0.)
    cur = (.5+B(-2*u))*D(-u)-(.5+B(r-2*u))*D(r-u)
    return mix,cur

def coeffs(m,r,c=1.,density=1.):
    u0=threshold(m,r,c,density)
    k,w,n,h,v,dr=tba(m,u0,c,density,True)
    s=h/(2*pi)
    chi=s*n*(1-n)
    assert np.all(np.diff(v)>0)
    assert np.all((abs(v)>r/2)==(abs(k)>u0))
    p=np.maximum(1-2*abs(v)/r,0.)
    C2=np.dot(w*chi*h**2,1+p)
    single=w*chi*h**3*(1-2*n)
    W=2*pi*dr*np.outer(w*chi*h,w*chi*h)
    assert abs(np.sum(w*n*s)-density)<1e-6
    assert abs(sum(w*chi*h*h)-density/2)<2e-6
    assert abs(sum(single)+3*W.sum()-density/4)<3.e-6
    mix,cur=boxes(v[:,None],v[None,:],r)
    sign=np.sign(v[:,None]*v)
    simple=1+p+(abs(v[:,None])<r/2)*(1+p+sign*(p-1))
    assert np.max(abs((mix+4*cur)/(2*r)-simple))<1.e-9
    static=single@(1+3*p)+1.5*np.sum(W*mix)/r
    dynamic=6*np.sum(W*cur)/r
    frozen=(single+3*W.sum(axis=1))@(1+3*p)
    return np.array([C2,static,dynamic,static+dynamic,frozen])

def nonlinear_test():
    # independently solve the flux equations with a perturbed density
    k,w,n,h,v,_=tba(24,None,1.,1.)
    s=h/(2*pi)
    rho=n*s
    T=1/pi/(1+(k[:,None]-k)**2)*w
    R=np.eye(len(k))-n[:,None]*T
    P=T@np.linalg.inv(R)
    eta=s*n*(1-n)*np.cos(2*k+.3)
    drho=solve(R,eta)
    def flux(t):
        y=rho+t*drho
        f=y/(1/(2*pi)+T@y)
        return R@solve(np.eye(len(k))-f[:,None]*T,f*k/pi)
    Q=eta/s*(P@(v*eta)-v*(P@eta))
    eps=.001
    err=np.max(abs((flux(eps)+flux(-eps)-2*flux(0))/(2*eps**2)-Q))
    assert err<2.e-8
    print("nonlinear flux Taylor coefficient OK")
    # check characteristic integration by splitting at all box endpoints
    for u,v in [(1.,3.),(-1.,4.),(4.,-7.),(8.,3.)]:
        r=10.
        M,J=boxes(u,v,r)
        def F(x,y):
            return sum(float(0<x+z<r) for z in [y,-y])
        cuts=sorted(set([-u,u,r-u,r+u,-v,v,r-v,r+v]))
        assert abs(sum((b-a)*F((a+b)/2,u)**2*F((a+b)/2,v)
                       for a,b in zip(cuts,cuts[1:]))-M)<1.e-10
        y=0.
        for i,edge in enumerate([-u,r-u]):
            h=.5+float(0<edge-u<r)
            y+=(-1)**i*h*(v-u)*quad(lambda t:F(edge+(u-v)*t,v),0.,1.,
                 points=[p for z in cuts if 0<(p:=(z-edge)/(u-v))<1])[0]
        assert abs(J-y)<1.e-10
    print("space and characteristic integrals OK")
    for a in [.25,1.,4.]:
        val=.25+3/(2*pi)*(np.arctan(a)+a/(1+a*a)-2*np.log1p(a*a)/a)
        def free(x):
            n=1/(1+x*x)
            return n*(1-n)*(1-2*n)*(1-x/a)
        assert abs(val-(.25+6/pi*quad(free,0,a)[0]))<1e-10
    print("Tonks-Girardeau limit OK")

if __name__=="__main__":
    with threadpool_limits(limits=1):
        nonlinear_test()
        print("c=density=1, T=1. r m  C2  C3_entropy  C3_flux  C3_total  C3_local_interpolation")
        for r in (1.,4.,8.,16.):
            rows = []
            for m in (64,128,256):
                y = coeffs(m,r)
                print("%2g %3d"%(r,m),*(f"{x:.7f}" for x in y))
                rows.append(y)
            assert max(abs(rows[-1]-rows[-2])[[0,3,4]])<2.e-5
