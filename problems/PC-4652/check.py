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
    assert isclose(var,copies*n0*(lam*vs)**2*q*(1-q),rel_tol=1e-8)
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
