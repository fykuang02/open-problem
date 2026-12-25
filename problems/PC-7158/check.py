"""Full vector field and slow-time Bessel profile checks."""
import numpy as np
from scipy.special import j0,ellipk,ellipj
w=np.sqrt(2)
# Exact agreement of mean actions and quartic energies
from fractions import Fraction as F
def moments(law):
    return tuple(sum(p*x**i for x,p in law) for i in range(3))
first=[(0,F(1,2)),(4,F(1,2))]
second=[(-2,F(1,6)),(2,F(1,2)),(4,F(1,3))]
assert moments(first)==moments(second)==(1,2,8)
print("limiting gap",(2/3)*(1-j0(1)))
def exact(n,e,u,b,t):
    # Coordinate u, momentum b. q=R cn(f*t+c | m), with f and m below.
    a=8*e/n
    E=(w*w*u*u+b*b)/2+a*u**4/4
    R=np.sqrt(4*E/(w*w+np.sqrt(w**4+4*a*E)))
    f=np.sqrt(w**2+a*R**2)
    m=a*R**2/(2*f**2)
    from scipy.special import ellipkinc
    c=np.where(b>0,-1,1)*ellipkinc(np.arccos(np.clip(u/R,-1,1)),m)
    sn,cn,dn,_=ellipj(c+f*t,m)
    return (w*R*cn-1j*R*f*sn*dn)/np.sqrt(2*w)
for n in (16,32,64):
    j=np.arange(n)
    basis=np.column_stack([np.cos(j*np.pi/2)+np.sin(j*np.pi/2),
                           np.cos(j*np.pi/2)-np.sin(j*np.pi/2)])/np.sqrt(n)
    x=np.array([.71,-.23])
    q=basis@x
    r=np.roll(q,-1)-q
    e=.02
    force=r+e*r**3
    assert np.linalg.norm(force-np.roll(force,1)+basis@(w*w*x+8*e*x**3/n))<1e-12
    # Use phase grids with an offset to avoid coordinate extrema.
    theta=2*np.pi*(np.arange(96)+.37)/96
    for A,B in [(3,1),(4,0)]:
        ap=np.sqrt(A)*np.exp(1j*theta[:,None])
        am=np.sqrt(B)*np.exp(1j*theta[None,:])
        c,d=(ap+am)/np.sqrt(2),(ap-am)/(1j*np.sqrt(2))
        for e in (.01,.002):
            t=n/(6*e*np.sqrt(A*B)) if B else n*n*w**5/(12*e**2*A*A)
            def solve(b):
                return exact(n,e,np.sqrt(2/w)*b.real,np.sqrt(2*w)*b.imag,t)
            prod=np.conj(solve(c))*solve(d)
            avg=-2*np.mean(prod.imag)
            err=abs(avg-(A-B)*j0(1))
            print(n,A,B,e,"absolute error",format(err,".5g"))
            assert err<.06
