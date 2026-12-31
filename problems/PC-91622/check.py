from itertools import product
from math import log, sqrt
for k in (2, 3, 4):
    count = 0
    for bits in product((0, 1), repeat=k*k):
        rows = [sum(bits[i*k:(i+1)*k]) for i in range(k)]
        cols = [sum(bits[i::k]) for i in range(k)]
        p = sum(bits)/(k*k)
        c = sum(a*b for a,b in zip(rows,cols))/k**3 - p*p
        assert p-p*p-c+1e-14 >= p*(1-p)/(1+sqrt(max(p,1-p)))
        count += 1
    print("Boolean tables checked", k, count)
n=20000
ps=[(1+(i+.5)/n)/3 for i in range(n)]
vs=[p*(1-p) for p in ps]
val=sum((1+sqrt(max(p,1-p)))/(2*v) for p,v in zip(ps,vs))/(3*n)
assert val < log(4)
print("Midpoint illustration, levels 1/3 and 2/3",round(val,9),"former", round(log(4),9))
