"""Reachable normal-force intervals in a chain."""
from itertools import product

def ranges(p,c):
    def passes(px,cx):
        l,h = 0,0
        out = [(0,0)]
        for v,w in zip(px,cx):
            l,h = max(0,l+v-w),h+v+w
            if l>h:
                return
            out.append((l,h))
        return out
    a = passes(p,c)
    b = passes([-x for x in reversed(p)],c[::-1])
    if a is None or b is None:
        return
    r = [(max(l,u),min(h,v)) for (l,h),(u,v) in zip(a,b[::-1])]
    if all(l<=h for l,h in r):
        return r

def brute(p,c):
    sol = []
    for bs in product(*(range(-w,w+1) for w in c)):
        f = [0]
        for x,u in zip(p,bs):
            f.append(f[-1]+x+u)
        if min(f)>=0 and f[-1]==0:
            sol.append(f)
    if sol:
        return [(min(a),max(a)) for a in zip(*sol)]

count = 0
for p in product(range(-2,3),repeat=4):
    for c in product(range(2),repeat=4):
        assert ranges(p,c) == brute(p,c)
        count += 1
print("integer interval systems checked", count)
# Left end (+4,3), right end (-4,-3), weights one.
# beta=3 allows forward, beta=5 is the reverse threshold.
for sign,beta,end_cap in [(1,3,0),(-1,3,0),(-1,5,4)]:
    assert end_cap**2+9 == beta**2
    r = ranges([4*sign,0,0,-4*sign],[end_cap,beta,beta,end_cap])
    print("sign",sign,"beta",beta,"ranges",r)
    if sign == 1:
        assert r[1] == (4,4)
    elif beta == 3:
        assert r is None
    else:
        assert r[1] == (0,0)
