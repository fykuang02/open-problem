"""Checks of slice harmonics, perimeter and the phase inequality."""
from cmath import exp
from math import pi, sqrt, cos, sin

def avg(xs):
    return sum(xs)/len(xs)

def triangular(N):
    xs = [(j+.5)/N for j in range(N)]
    def mode(m):
        return avg([exp(-2j*pi*(2*min(x,1-x)+m*x)) for x in xs])
    err = abs(mode(1)+4j/(3*pi))
    print("triangular, N, abs(mean), diagonal error",N,format(abs(mode(0)),'.2e'),format(err,'.2e'))
    assert abs(mode(0)) < 1e-12 and err < 5/N**2
    assert abs(avg([abs(2 if x<.5 else -2) for x in xs])-2) < 1e-10
    return err

def multiband(m, j, N=8192):
    # H=L=1, shear irrational. Both boundaries vary smoothly.
    sigma=sqrt(2)-1
    q=2*pi*m
    slope=sigma+j/m
    amp=.05/m
    width=2/(pi*sqrt(3)*m)
    h=lambda x:sqrt(1+x*x)
    ab=[]; cs=[]; ws=[]; diag=[]; error=0.
    for r in range(N):
        x=(r+.5)/N
        c=slope*x+amp*sin(2*pi*x)
        cp=slope+2*pi*amp*cos(2*pi*x)
        w=width+amp*cos(2*pi*x)
        wp=-2*pi*amp*sin(2*pi*x)
        assert 0<w<1/m
        cs.append(abs(cp))
        ws.append((wp/2)**2)
        ab.append((h(cp-wp/2)+h(cp+wp/2))/2)
        for k in range(1,m+1):
            F=sum(exp(-2j*pi*k*(c+t/m))*sin(pi*k*w)/(pi*k) for t in range(m))
            exact=0 if k<m else exp(-1j*q*c)*sin(pi*m*w)/pi
            error=max(error,abs(F-exact))
        diag.append(F*exp(1j*q*slope*x))
    assert error<1e-12 and abs(avg(diag))>0.1
    # For j nearest to -m*sigma the diagonal realizes lambda.
    assert abs(m*slope)<.5
    B=abs(slope)+3*pi*amp
    deficit=q*(avg(ab)-h(slope))
    lower=q*(avg(ws)+avg([(v-avg_cs)**2 for avg_cs in [avg(cs)] for v in cs]))/(2*h(B)**3)
    assert deficit>=lower>0
    print("bands, lift, lambda, perimeter excess over visible mode, lower bound",
          m,j,*(format(v,'.8f') for v in (q*abs(slope),deficit,lower)))

if __name__=="__main__":
    a=triangular(1024)
    b=triangular(4096)
    assert b<a/15
    for m in (1,2,3,5):
        multiband(m,round(-m*(sqrt(2)-1)))
