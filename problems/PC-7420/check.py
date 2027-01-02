"""Independent angle, radial, band and covariance checks of the defect formulas."""
import math
import numpy as np

# Use L=zeta=eta=1, xi=0.7 and a=0.
xi=.7
tau=2*math.pi
ang=tau*np.arange(4096)/4096
def A(p,k):
    B=np.hypot(k,1)
    return tau*(k/(B+1))**p*(p/B**2+1/B**3)
def J(n,x):
    # Small arguments here, evaluated by series without SciPy.
    n=abs(n)
    z=(x*.5)**n/math.factorial(n)
    ans=z
    for j in range(1,60):
        z=z*(-x*x)/(4*j*(j+n))
        ans+=z
    return ans
def kernel(m,a,n,b,kd,psi):
    def F(l,u):
        return (-1j)**abs(l)*J(l,kd)*math.cos(l*psi+u)
    return .5*((-1j)**abs(m)*1j**abs(n)*(F(m-n,a-b)-F(m+n-4,a+b))).real

errs=[]
charges=(1,-1,2,-2)
for m in charges:
    for k in (.2,1,5,11):
        for phi in (0.,.1,.77,2.21):
            a=.39
            # Integrate r analytically at a fixed polar angle, then average angles.
            direct=tau*np.mean(np.sin(m*ang+a-2*phi)/(1+1j*k*np.cos(ang-phi))**2)
            mode=(-1j)**abs(m)*A(abs(m),k)*np.sin((m-2)*phi+a)
            errs.append(abs(mode-direct))
assert max(errs)<1.e-12
print("mode max error %.2e"%max(errs))
errs=[]
for m in charges:
    for n in charges:
        for kd in (0.,.5,2.,4.,8.):
            for psi in (.321,1.804):
                a,b=.42,.71
                f=(-1j)**abs(m)*np.sin((m-2)*ang+a)
                g=(-1j)**abs(n)*np.sin((n-2)*ang+b)
                val=np.mean(np.exp(-1j*kd*np.cos(ang-psi))*f*g.conj())
                errs.append(abs(kernel(m,a,n,b,kd,psi)-val))
                if m==2 and abs(n)==1:
                    sign,order=(-1,1) if n==1 else (1,3)
                    pred=sign*J(order,kd)*math.sin(a)*math.sin(b-order*psi)
                    errs.append(abs(val-pred))
assert max(errs)<1.e-11
print("pair and mixed-sign checks",len(errs),"max error %.2e"%max(errs))
# A controlled orientation flip of the positive pair with the same two self weights.
psi=.37
for k in (1.,3.,5.):
    a=-A(2,k)*np.exp(-1j*k*np.cos(ang-psi))
    b=-1j*A(1,k)*np.cos(ang-psi)
    diff=np.mean(abs(a+b)**2-abs(a-b)**2)
    assert abs(diff+4*A(2,k)*A(1,k)*J(1,k))<1.e-11
    print("k, contrast before Stokes factor",k,round(diff,8))

# Unit density of each species, b=1, alpha_{+1}=pi/4, no connected pair contribution.
def S(k):
    H=1/(1+xi/k**2)
    return H**2*(A(1,k)**2+A(2,k)**2)
C=tau**2*5
grid=(np.arange(12000)+.5)/12000+1
for K in (10.,100.,1000.,10000.):
    k=K*grid
    B=K**5*np.mean(S(k)/(4*math.pi*k))
    lim=C*(1-2**-4)/(16*math.pi)
    print("band K and scaled ratio",int(K),round(B/lim,7))
assert abs(B/lim-1)<.001
# Integrate the leading interval k <= 1/r using positive small-argument decrements.
ratios=[]
for y in (5.,10.,20.,40.,80.):
    logk=np.linspace(-15,y,50001)
    k=np.exp(logk)
    x=np.exp(logk-y)
    dec=(x*x/4)*(1-x*x/16+x**4/576-x**6/36864+x**8/3686400)
    v=dec*S(k)*k*k/tau
    val=(v[:-1]+v[1:]).mean()*.5*(y+15)
    ratios.append(val/(math.exp(-2*y)*y*C/(8*math.pi)))
assert ratios==sorted(ratios) and abs(ratios[-1]-1)<.03
print("partial cusp integral / asymptotic",*[round(r,6) for r in ratios])

# Exact coefficient/statistics split on synthetic snapshots.
rng=np.random.default_rng(447)
def F():
    z=rng.normal(size=(5,256))+1j*rng.normal(size=(5,256))
    return (z@z.conj().T).real/256
M,N=F(),F()
a,b=rng.normal(size=(2,5))
A0,A1=np.outer(a,a),np.outer(b,b)
split=np.trace((A1-A0)@(N+M)+(A1+A0)@(N-M))/2
assert abs(split-(b@N@b-a@M@a))<1.e-12
print("matched elasticity split passed")
