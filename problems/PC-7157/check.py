"""Acoustic cell transfer and fractional symbol checks. No fitted exponents."""
from math import pi, sin, cos, exp, expm1
import numpy as np
from scipy.integrate import quad, solve_ivp

alpha = 5 / 3
c, nu = pi, 0.76
S = 2*pi
def U(x):
    return 2.0 + 0.31*cos(x) - 0.22*sin(2*x)
def H(x):
    return 0.24*cos(x) + 0.16*sin(3*x)
def d(x):
    return -0.24*sin(x) + 0.48*cos(3*x)

# Compute the periodic solution by a single flight and a geometric sum.
def integral(x, y, sig):
    a = y**alpha
    def integrand(l):
        return a*U(x-sig*l)*exp(-a*l-sig*(a/y)*(H(x)-H(x-sig*l)))
    return quad(integrand, 0, S, epsabs=1.e-13, epsrel=1.e-13)[0]/(-expm1(-S*a))

# Propagate the affine map w(L) = A(L)*w(0)+B(L) forward in flight length.
def transfer(x, y, sig, offset=0.):
    a = y**alpha
    def rhs(l, w):
        z = x+sig*l
        g = a*(1+(d(z)+offset)/y)
        return [-g*w[0], a*U(z)-g*w[1]]
    ans=solve_ivp(rhs, (0., S), [1., 0.], method='DOP853',
                  atol=1.e-14, rtol=1.e-12)
    assert ans.success
    A,B=ans.y[:,-1]
    assert abs(A-exp(-S*a*(1+offset/y)))<3.e-11
    return B/(1-A)

for y in (.018, .1, .56, 1.5, 5.):
    vals=[]
    for sig in (-1,1):
        for x in (.3, 1.7, 4.3):
            w=integral(x,y,sig)
            assert abs(w-transfer(x,y,sig))<1.e-9
            vals.append(w)
    print('y',y,'range',round(min(vals),6),round(max(vals),6))
assert transfer(.3,.01,1,.4)<.1
assert transfer(.3,.01,-1,-.4)<0
print('nonzero mean causes depletion or sign failure in soft cell')

def moment(xi,j):
    p=(alpha+1-j)/(2*alpha)
    return pi/(2*alpha*sin(pi*p))*abs(xi)**(2*p-2)
ratios=[]
for T,q in [(1.,1.),(.5,2.),(3.,-1.),(3.,8.)]:
    xi=c*q/(nu*T*T)
    A,B,C=[moment(xi,j) for j in (0,1,2)]
    corr=B/C
    def current(k):
        y=exp(k)
        return -2*xi*y**alpha*(1-corr/y)/(y**(2*alpha)+xi**2)
    def quadrature(j):
        return quad(lambda k:current(k)*exp((1-j)*k),-80.,80.,
                    epsrel=2.e-12,epsabs=2.e-12,points=[0.])[0]
    assert abs(quadrature(1))<1.e-9
    decay=-q*c*quadrature(0)
    expected=2*q*c*xi*(A-B*B/C)
    assert expected>0 and abs(decay/expected-1)<1.e-10
    ratios.append(decay*T**(6/5)/abs(q)**(8/5))
    print('T',T,'q',q,'decay',round(decay,6))
assert np.ptp(ratios)<1.e-9
print('common amplitude',round(ratios[0],7))

# Prescribed optical profile, physical averaging has weight U^{-2}.
Z=quad(lambda x:U(x)**(-2),0,S)[0]
Tb=quad(lambda x:1/U(x),0,S)[0]/Z
Us=quad(U,0,S)[0]/S
target=2*(Us-Tb)/c
assert target>0.
print("two-sign log coefficient",target)
for y in [.1,.01,.001,.0001]:
    physical=quad(lambda x:(integral(x,y,+1)+integral(x,y,-1))/U(x)**2,0,S,epsabs=1e-10)[0]/Z
    observed=(physical-2*Tb)/c
    print("y",y,"two-sign physical excess / c",observed)
assert abs(observed-target)<1e-5
