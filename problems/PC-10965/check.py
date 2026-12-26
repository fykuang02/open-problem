"""Field-comparison inequalities. Source numbers: Rower et al., Table S2."""
import numpy as np
from math import pi, sqrt, exp, cosh, log
from scipy.integrate import quad

# B in G, plateaux in (micro Phi_0)^2/Hz, tabulated Gamma in 1/s.
fit = {20:(97.1,.5,.438,.003),50:(239.,1.,.890,.006),
       80:(309.,2.,1.301,.009),100:(219.5,.9,.631,.003)}
def psd(B,f,s=0):
    a,da,width,dw=fit[B]
    return (a+s*da)/(1+(2*f/(width+s*dw))**2)


def comparison(x,y,f,a,b):
    q=f/sqrt(a*b)
    assert .01<=q<=10
    m=psd(y,f)/psd(x,q)
    print(f"{x:3d} to {y:3d} G at {f:.3f} vs {q:.4f} Hz   ratio {m:.4f}   allowed [{1/b:.4f},{1/a:.4f}]")
    if m>1/a:
        violation=a*psd(y,f,-3)/psd(x,q,3)
    elif m<1/b:
        violation=psd(x,q,-3)/psd(y,f,3)/b
    else:
        return
    print(f"   central outside by {max(a*m,1/b/m):.4f}x   after 3 fit-error box {violation:.4f}x")
    assert violation>1


print("Pure detuning")
for x,y,f in [(20,50,.4),(50,80,.4),(20,80,.4),(80,100,1.)]:
    comparison(x,y,f,(x/y)**2,1)
print("Direct field acceleration, up to fourth power")
for x,y in [(20,50),(50,80)]:
    comparison(x,y,.18,1,(y/x)**4)
print("Combined detuning, field-independent and direct terms")
for x,y,f in [(80,100,1.),(80,100,2.),(20,80,1.)]:
    comparison(x,y,f,(x/y)**2,(y/x)**4)
print("B   integral 0.05-5 Hz   full positive half   PSD at MHz   quasi-static rate (/us)   echo/Ramsey")
for B,(A,_,width,_) in fit.items():
    V=pi*A*width/4
    integ=quad(lambda f:psd(B,f),.05,5)[0]
    u=pi*width*1.e-6
    # Stable integral of exp(-u*|t-s|) times the two signs on the unit interval.
    same = lambda l: 2*quad(lambda t:(l-t)*np.expm1(-u*t),0,l)[0]
    ram=1+same(1.)
    echo=4*same(.5)-same(1.)
    assert abs(echo/ram-u/6)<1e-11
    print(f"{B:3d}   {integ:10.4f} {V:13.4f}  {psd(B,1e6):11.4g} {2*pi*.026*sqrt(V/2):15.5f} {echo/ram:16.6g}")
print("Polarized product variance ratio 100/80",round((cosh(80*2.8/1600)/cosh(100*2.8/1600))**2,6))
print("100/80 required b at 1, 2 Hz for a=0.64")
for f in (1.,2.):
    # b*S2(f) >= A1/(1+4*f*f/(a*b*Gamma1^2))
    req=fit[80][0]/psd(100,f)-4*f*f/(.64*fit[80][2]**2)
    print(f,req)
print("Noncommuting graph checks")
rng=np.random.default_rng(3698)
def spectrum(L,f):
    return 4*np.linalg.inv(L+(2*pi*f)**2*np.linalg.inv(L))
for trial in range(40):
    C=rng.normal(size=(7,13))
    weights=np.exp(rng.uniform(-2,2,13))
    a,b=.25,16.
    X=(C*weights)@C.T
    Y=(C*weights*rng.uniform(a,b,13))@C.T
    assert np.linalg.norm(X@Y-Y@X)>1e-3
    for f in (.01,.2,1.,20.,1e6):
        U=spectrum(X,f/sqrt(a*b))
        V=spectrum(Y,f)
        assert np.linalg.eigvalsh(V-U/b)[0]>0
        assert np.linalg.eigvalsh(U/a-V)[0]>0
print("200 strict two-sided matrix tests passed")

print("No single field-dependent scalar variance multiplier fits both frequencies")
for x,y,b,l,h in [(20,80,1.,.4,.05),(80,100,(100/80)**4,.1,2.)]:
    a=(x/y)**2
    req=a*psd(y,l,-3)/psd(x,l/sqrt(a*b),3)
    cap=b*psd(y,h,3)/psd(x,h/sqrt(a*b),-3)
    print(f"{x} to {y} G: at {l} Hz require >= {req:.6f}, at {h} Hz require <= {cap:.6f}")
    assert req>cap
