from itertools import product
from fractions import Fraction as Q
# Strongly bimodal normalized tilts with integer mean. Count all ordered pairs.
for v in (2,4,6,8):
    law={w:(100 if sum(w) in (0,v) else 1) for w in product((0,1),repeat=v)}
    k=v//2
    M=sum(law.values())
    assert sum(sum(w)*a for w,a in law.items())==k*M
    events=[0]*(v+1)
    for x,a in law.items():
        for y,b in law.items():
            hits=[j for j in range(v+1) if sum(y[:j]+x[j:])==k]
            if sum(x)>=k>=sum(y):assert hits
            for j in hits:events[j]+=a*b
    assert max(events)*(v+1)**3>=M*M
    print(v,'best cut probability',Q(max(events),M*M))
for h in range(1,101):
    for j in range(h+1):
        assert Q((j+1)*(h-j+1),h+1)<=h+1
print('interval determinant ratios checked')
