from fractions import Fraction as F
from math import ceil
from itertools import combinations

b, bp = F(4362784,10**7), F(4362756,10**7)
x = F(23047194,10**12)
assert (x-x*x/2)/2 > 4*(b-bp)
# 2 beta > 0.87, exp(2 beta) - exp(-2 beta) > 4 beta
# exp(22 beta) < exp(10) < (11/4)^10 by the series for e
skipped = 2*(2*bp)**2*4*bp/(4*F(11,4)**10)
assert skipped > 4*(b-bp)
print("needed log gap",float(4*(b-bp)))
print("certified lower credits",float((x-x*x/2)/2),float(skipped))

cases = 0
for n in range(1,7):
    pin = [(i,j) for i in range(-n,n+1) for j in (-n-1,n+1)]
    pin += [(j,i) for i,j in pin]
    total = sum(F((a[0]-b[0])**2,(a[0]-b[0])**2+(a[1]-b[1])**2)
                for a,b in combinations(pin,2))
    assert 4*total == len(pin)*(len(pin)-1)
    for m in (F(1,3),F(1),F(7,5)):
        h = [ceil(m*y[0]) for y in pin]
        ind = list(range(min(h)+1,max(h)+1))
        def cost(lo,hi):
            z = [sum(v >= k for k in ind[lo:hi]) for v in h]
            return sum((a-b)**4 for a,b in combinations(z,2))
        single = sum(cost(i,i+1) for i in range(len(ind)))
        extra = 0
        for i,j in combinations(range(len(ind)),2):
            cross = cost(i,j+1)-cost(i+1,j+1)-cost(i,j)+cost(i+1,j)
            assert cross == sum(a<ind[i] and b>=ind[j] for a in h for b in h)*(
                (j-i+1)**4-2*(j-i)**4+(j-i-1)**4)
            extra += cross
        assert single+extra == cost(0,len(ind))
        cases += 1
print("square symmetry and nested decompositions",cases)
