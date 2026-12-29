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
