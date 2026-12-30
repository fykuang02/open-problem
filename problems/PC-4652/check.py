"""Independent labels versus pair-locked histories."""
from itertools import product
from math import log, isclose
from collections import Counter
from math import comb

q,m,n0 = .3,2,4
M = 6
N = M*n0
b,lam,vs = 1.5,.04,.8

def check(copies):
    total = H = second = mean = mean_phi = 0.
    counts = Counter()
    for v in product(range(m+1),repeat=M//copies):
        j = sum(x>0 for x in v)
        k = j*copies
        p = (1-q)**(len(v)-j)*(q/m)**j
        counts[k] += 1
        volume = N*vs*(b+lam*k/M)
        total += p
        H -= p*log(p)
        second += p*volume**2
        mean += p*volume
        mean_phi += p/(b+lam*k/M)
    assert isclose(total,1)
    s = (-(1-q)*log(1-q)-q*log(q/m))/n0
    assert isclose(H/N,s/copies)
    assert isclose(mean/(N*vs),b+lam*q)
    var = (second-mean*mean)/N
    assert isclose(var,copies*n0*(lam*vs)**2*q*(1-q),rel_tol=1e-8,abs_tol=1e-11)
    if copies == 1:
        assert all(counts[k]==comb(M,k)*m**k for k in range(M+1))
    print("copies %d  entropy/N %.9f  var/N %.9f  mean phi %.9f" %
          (copies,H/N,var,mean_phi))

check(1)
check(2)
# Piecewise-linear inverse density with three upward jumps.
v = b
integral = 0
for i in range(10):
    slope = .02*(1+i%2)
    smooth = .1*slope
    v += smooth
    integral -= smooth
    if i in (2,4,7):
        v += lam/M
residual = v-b+integral
assert isclose(residual,3*lam/M)
print("residual %.9f" % residual)


# Enumerate either sign and the degenerate zero case.
for lam in (-.04,0.):
    check(1)
    check(2)
# Signed variants. States 1 and 2 have opposite jump signs at equal weights.
ell=.04
for kplus in (0,1,2):
    delta=(2*kplus-m)/m
    mean=moment=H=0.
    for x in product(range(m+1),repeat=M):
        k=sum(j>0 for j in x)
        p=(1-q)**(M-k)*(q/m)**k
        D=ell*sum(1 if 0<j<=kplus else -1 if j else 0 for j in x)/M
        H-=p*log(p)
        mean+=p*D
        moment+=p*D*D
    var=moment-mean**2
    inferred=(M*var+mean**2)/ell**2
    assert isclose(mean,ell*q*delta,abs_tol=1e-12)
    assert isclose(q,inferred)
    assert isclose(H/N,(-(1-q)*log(1-q)-q*log(q/m))/n0)
    print('plus variants %d D %.6f MVar %.8f inferred q %.6f entropy %.6f'%(kplus,mean,M*var,inferred,H/N))
