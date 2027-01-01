"""Finite checks of shell estimates, projection caps and scale comparisons."""
from math import exp, expm1, fsum, log, sqrt, log1p, comb


def gaussian(s):
    return exp(1.01*s-0.16*s*s/l)


assert -expm1(-.02) > .01*1.97 and 1.97**2/24 > .16
assert .02 + 1.01**2/.64 < 1.7
for d in [10**j for j in (8, 16, 32, 64, 128)]:
    l=log(d)
    end=int(12*l)
    assert 1.01-.16*(2*end+1)/l < log(.5)
    # Adjacent ratios decrease. Include earlier shells as an infinite geometric sum.
    total=fsum(gaussian(x) for x in range(end))+2*gaussian(end)+1/expm1(1.01)
    peak=1.01*l/.32
    envelope=exp(1.01**2*l/.64)*(1+sqrt(3.141592654*l/.16))+1/expm1(1.01)
    assert total<=envelope
    assert abs(log(gaussian(round(peak))) - (1.01**2*l/.64-.16*(round(peak)-peak)**2/l))<1e-10
    # Prove a geometric majorant of all displacement failures after scaling by d^125.
    ratio_log=1.01-1024
    cap=-2048*(.25*l)**2/l + 128*l + 1.01 - log1p(-exp(ratio_log))
    assert abs(cap-1.01)<1e-10
    for j in range(12):
        assert 128*l+1.01*(j+1)-2048*(.25*l+j)**2/l <= 1.01+j*ratio_log+1e-9
    B=.5*d*(l-log(l))+d*log(128)
    print("log10 d, shell bound log_d, trial cost/(d log d), cap/d^-125",
          len(str(d))-1, round(.02+log(total)/l,6),round(B/(d*l),6),round(exp(cap),6))

# Independent exact integral of the one-dimensional marginal for odd dimensions.
from fractions import Fraction as F
for d in (3,7,15,31):
    m=(d-1)//2
    def integ(z):
        return sum(F((-1)**i*comb(m,i),2*i+1)*z**(2*i+1) for i in range(m+1))
    for z in [F(a,20) for a in range(1,20)]:
        p=F(1,2)*(1-integ(z)/integ(F(1)))
        assert 0<=p and float(p)<=exp(-d*float(z)**2/2)
print("76 exact marginal cap checks passed")
