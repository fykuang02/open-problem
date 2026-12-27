"""Sharp inverse constraints for a nominal trapped-ion scan."""
from math import pi, sqrt, exp, log
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

alpha, floor_slope = 1.7,.6
F = 1.1e-16
d = 75e-6
w = 2*pi*2.6e6
factor = 32*pi*d**4/3
delta = alpha-floor_slope
a,b = alpha*(2-alpha),2*(1-alpha)*delta
z_min = delta/(2-alpha)
z = (-3*b+sqrt(9*b*b+32*a*delta*delta))/(4*a)
def variance(x):
    u = alpha+delta/x
    return factor*F*w*x/(2*sqrt(u*(2-u)))
opt = minimize_scalar(variance,bounds=(z_min+1.e-6,100.),method='bounded')
assert abs(opt.x-z)<.0001
# One-sided electric field spectrum for the axial mode.
from scipy.constants import hbar,e,atomic_mass
m=9.012*atomic_mass
coef=4*m*hbar*w/e**2
print("Unconstrained optimum would imply heating rate", (1+z)*F/coef)
for rate in [2.1,2.3,2.5]:
    y=coef*rate/F-1
    V=variance(y)
    print("rate %.2f y %.5f slope %.6f area PSD %.5g variance bound %.5g rms bound %.5f microvolt"%
          (rate,y,alpha+delta/y,factor*F*y,V,sqrt(V/1.e-12)*1.e6))
# Construct an extremizer at a single frequency with given log slope and zero log curvature.
for u in (1.,1.3,1.7):
    r = sqrt(1-u*(2-u)/2)
    vals=[1-r,1+r]
    times=[sqrt(x/(2-x))/w for x in vals]
    p=(u-vals[0])/(2*r)
    probs=[1-p,p]
    def PSD(t):
        return sum(4*l*pt/(1+(w*exp(t)*l)**2) for l,pt in zip(times,probs))
    h=.0002
    ah = (log(PSD(-h))-log(PSD(h)))/(2*h)
    dh = (2*log(PSD(0))-log(PSD(h))-log(PSD(-h)))/h**2
    assert abs(ah-u)<1.e-6 and abs(dh)<1.e-6
    assert abs(PSD(0)*w/sqrt(2*u*(2-u))-1)<1.e-12
    print("alpha %.1f saturation times ns %.5f %.5f slow weight %.6f" %
          (u,1.e9*times[0],1.e9*times[1],p))

# Positive region K_0>R*K_D in units of d. Integrate over the Apollonius disk.
D=100/75
ratios=[4.]
for rate in [.6,1.3]:
    R=2.3/rate
    err=R*sqrt((.2/2.3)**2+(.2/rate)**2)
    print("measured ratio %.6f propagated SE %.6f"%(R,err))
    ratios.extend([R,R-err,R+err])
for R in ratios:
    t=R**.2
    center=-D/(t-1)
    radius=sqrt(center**2+D**2/(t-1)-1)
    def strip(x):
        zmax=sqrt(max(0,radius**2-(x-center)**2))
        def fn(z):
            return z*z*((1+x*x+z*z)**-5-R*(1+(x-D)**2+z*z)**-5)
        return 2*quad(fn,0,zmax,epsabs=1.e-12)[0]*24/pi
    I=quad(strip,center-radius,center+radius,epsabs=1.e-10)[0]
    assert 0<I<1
    contrast=1+(R-1)/I
    print("ratio %.6f positive mass %.8f minimum patch contrast %.7f"%(R,I,contrast))

# Check mixed relaxation/diffusion identities at finite surface length scale.
for nu, diff, ell in [(0.,.2,0.),(.3,.2,.1),(1.,0.,0.)]:
    def f(k,w,d):
        g=nu+diff*k*k
        return k**3*exp(-2*k*d-ell**2*k*k)*g/(w*w+g*g)
    def integral(w,d):
        return quad(lambda k:f(k,w,d),0,float("inf"),epsabs=1.e-12)[0]
    def mean(fun):
        return quad(lambda k:f(k,1,1)*fun(k),0,float("inf"),epsabs=1.e-12)[0]/integral(1,1)
    h=.00001
    a=(log(integral(exp(-h),1))-log(integral(exp(h),1)))/(2*h)
    b=(log(integral(1,exp(-h)))-log(integral(1,exp(h))))/(2*h)
    x=lambda k:2/(1+(nu+diff*k*k)**2)
    y=lambda k:diff*k*k/(nu+diff*k*k)
    pred=4+2*mean(lambda k:y(k)*(x(k)-1)-(ell*k)**2)
    assert abs(a-mean(x))+abs(b-pred)<1.e-7
    assert mean(y)<=2-a+(b-4)/2+10.5*ell**2+1.e-7
    print("alpha %.6f beta %.6f diffusion fraction %.6f"%(a,b,mean(y)))
