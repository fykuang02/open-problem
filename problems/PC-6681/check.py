"""Finite windows for the proposed two-coupling flow. No network data fitted here."""
from math import exp,log,sqrt
from scipy.integrate import solve_ivp
from scipy.special import beta
import numpy as np
def exit_time(x0,y0,A,B,method='DOP853',tol=2.e-12):
    # Integrate in v=log(y/y0) with log x as dependent variable.
    def fun(v,z):
        x=exp(z[0]);y=y0*exp(v)
        denom=B*x*x+y*y
        return ((-x*x+A*y*y/x)/denom,1/denom)
    sol=solve_ivp(fun,(0,-log(y0)),(log(x0),0.),method=method,rtol=tol,atol=tol*0.01)
    assert sol.success
    return sol.y[1,-1]
def prediction(x0,y0,A,B):
    K=3+2*B
    I=(K/3)**(2/K)*beta(2/K,2/3-2/K)/K
    return I*x0**(-2)*(A*y0*y0/x0**3)**(-2/K)
def windows(x0,A,B,y0):
    out=[]
    for method,tol in [('DOP853',2e-12),('RK45',1e-10)]:
        vals=[exit_time(x0,y0*j,A,B,method,tol) for j in [1,3]]
        out.append((vals[0]-vals[1])/log(3))
    assert abs(out[0]-out[1])<1e-6
    print('x0 %.6g A %.6g B %.6g y %.6g  secant %.8f check %.8f'%(x0,A,B,y0,*out))
print('Secants for [y,3y].')
for x0 in [.10,.08]:
    for y0 in [.01,.003,.001,.0001,1e-8]:
        windows(x0,2,40,y0)
for B in [1.,4.,40.]:
    print('B',B,'slope exponent',4/(2*B+3),'A=0 exponent',2/(B+1))
    for k in [4,12,28,56]:
        y0=10.**(-k)
        t=exit_time(.1,y0,2.,B)
        ratio=t/prediction(.1,y0,2.,B)
        print('k %2d log_xi %.10g ratio %.10f'%(k,t,ratio))
        if k==56:assert abs(1-ratio)<0.005
    # For A=0 compare to exact finite threshold y=1.
    from scipy.optimize import brentq
    for y in (.015,.003):
        x=.1
        def residual(l):
            g=1+2*x*x*l
            return (y**-2-(g**(1+B)-1)/(x*x*(1+B)))*g**(-B)-1
        exact=brentq(residual,0,1.e5)
        assert abs(exact-exit_time(x,y,0.,B))<1e-7
print('Cross-checks passed.')
