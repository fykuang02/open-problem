from itertools import product
# Test first-hit convention and loss count on all short flight sequences.
for m in range(1,5):
    k=0
    for a in product((0,1,2,5),repeat=2*m):
        j=next((i for i in range(m,2*m+1) if sum(a[:i])>=m),2*m)
        assert j>=m and sum(x>1 for x in a[:j])<=m
        assert j==2*m or sum(a[:j])>=m
        k+=1
    print("m",m,"words",k)
# Equal disks of radius 1/10, centers at integer distances >=1.
# Minimal tangent-end segment = sqrt(1-r^2)-r.
from math import sqrt
assert sqrt(1-.1**2)-.1>.89>.8
print("Disk example, d = 0.8 and d_g =",round(sqrt(.99)-.1,8))
