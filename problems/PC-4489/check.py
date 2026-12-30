from itertools import product
from collections import Counter
import mpmath as mp
mp.mp.dps = 45
pi, sq = mp.pi, mp.sqrt
c = Counter()
for i,j,k,l in product(range(3), repeat=4):
    if i != j and k != l:
        c[j == k,(i,j,k,l).count(2)] += 1
assert [[c[s,r] for r in range(3)] for s in (False,True)] == [[2,12,10],[2,4,6]]
print("counts", [[c[s,r] for r in range(3)] for s in (False,True)])
I = 2*mp.quad(lambda x: mp.log1p(2*x/(1+x*x-x))/x,[0,1])/(8*pi**4)
J = mp.quad(lambda r: -3/(4*r*r+3),[0,1,mp.inf])/(2*pi*pi)**2
def near(a,b):
    assert abs(a-b) < mp.mpf("1e-38")
near(I,1/(24*pi**2))
near(J,-sq(3)/(16*pi**3))
K = [(4*pi)**4*(I*c[False,r]+J*c[True,r]) for r in range(3)]
near(K[0],4*pi*(16*pi/3-8*sq(3)))
near(K[1],64*pi*(2*pi-sq(3)))
near(sum(K),64*pi*(4*pi-3*sq(3)))
print("positive coefficients before the overall minus", [mp.nstr(x,18) for x in K])
print("repeated-exchange and equal-length checks passed")

# Wang and Tan (33)-(36), m=1. At a=1 this polynomial has degree two in b.
# Interpolate by evaluating the original indexed sums at 0, +1 and -1.
def wt(b):
    a=[1,1,b]
    u=[x*(sum(a)-x) for x in a]
    w=[-sq(3)*v/2 + pi*(sum(u)-v)/3 for v in u]
    Jsum=sum(a[i]*2*sum(w[j]*a[j] for j in range(3) if j!=i) for i in range(3))
    ms=2*sq(3)/pi**2
    return (ms*Jsum)/(sq(3)/(8*pi**3))
w0,wp,wm=map(wt,[0,1,-1])
for ours,theirs in zip(K,[w0,(wp-wm)/2,(wp+wm)/2-w0]):
    near(ours,theirs)
print('Wang-Tan log: all three coefficients match')
