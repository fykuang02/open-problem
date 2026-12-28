"""Exact small bridge tests and rational numerical margins."""
from fractions import Fraction as Q
from itertools import permutations
def log_interval(x):
    y = (x-1)/(x+1)
    s = 2*sum(y**k/k for k in range(1,161,2))
    return s, s+2*y**161/(161*(1-y*y))
assert 5**100*Q(4,5)**41 < Q(457,100)**100
assert Q(476,100)**4<520
lo,hi=[x*Q(19,3300) for x in log_interval(Q(85,52))]
# Bound H(eta) <= eta * [log(1/eta)+1], rescale before expanding.
eta=Q(3,10000)
cost=eta*(1+12*log_interval(Q(2))[1]+log_interval(Q(500,457))[1]+hi)
# Use 1/eta < 3400 and refine 2^12 by subtracting ln(4096/3400).
cost-=eta*log_interval(Q(4096,3400))[0]
assert lo>Q(282,100000) and lo-cost>Q(6,100000)
assert max(4*d+6*d*min(2,6-d) for d in range(7))==64
assert 4*64+5*4+4*12 <=330
print("Delta %.10f; conservative log margin %.10f"%(lo,lo-cost))
# Use 3D integer tuples. First direction defines the bridge axis.
O=(0,0,0)
D=[tuple(s*int(i==j) for i in range(3)) for j in range(3) for s in (1,-1)]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def bridges(n,v=(O,)):
    if len(v)==n+1:
        if v[-1][0]==max(z[0]for z in v):yield v
        return
    for d in D:
        y=add(v[-1],d)
        if y[0]>0 and y not in v:yield from bridges(n,v+(y,))
def choices(v):
    n=len(v)-1
    end=add(v[-1],D[0])
    C=sum(add(x,d) in v[i+2:] for i,x in enumerate(v) for d in D)
    moves=[]
    for i in range(n):
        if i and sub(v[i],v[i-1])!=sub(v[i+1],v[i]):
            y=add(v[i-1],sub(v[i+1],v[i]))
            if y not in v:
                moves.append((i-1,i+1,(v[i],),(y,),4))
        options=[(add(v[i],d),add(v[i+1],d)) for d in D
                 if add(v[i],d) not in v and add(v[i+1],d) not in v]
        for a,b in permutations(options,2):
            moves.append((i,i+1,a,b,1))
    assert sum(m[-1] for m in moves)>=6*n-10*C
    return [m for m in moves if m[0]>0 and end not in m[2]+m[3]]
def verify(v,moves):
    strands=[]
    for j in (2,3):
        r=[D[1]]
        pos=0
        for m in moves:
            r.extend(v[pos:m[0]+1]);r.extend(m[j])
            pos=m[1]
        r.extend(v[pos:]);r.append(add(v[-1],D[0]))
        assert all(0<=x[0]<=r[-1][0] for x in r[1:])
        assert len(set(r))==len(r)
        assert all(sub(a,b) in D for a,b in zip(r,r[1:]))
        strands.append(r)
    x,y=strands
    assert len(x)==len(y)
    assert {a for a,b in zip(x,y) if a==b}==set(x)&set(y)
    assert sum(a==b for a,b in zip(x[1:],y[1:]))==len(v)+1-sum(m[-1]==4 for m in moves)
    dec=[v0 for i,v0 in enumerate(x) if x[i]==y[i] or (x[i-1]==y[i-1] and x[i+1]==y[i+1])]
    assert tuple(dec[1:-1])==v
for n,expected in enumerate((1,5,21,89,369),1):
    count=single=pair=0
    for v in bridges(n):
        count+=1
        ms=choices(v)
        for a in ms:
            verify(v,[a])
            single+=1
            for b in ms:
                if a[1]<b[0] and not (set(a[2]+a[3])&set(b[2]+b[3])):
                    verify(v,[a,b])
                    pair+=1
    assert count==expected
    print("n=%d bridges=%d admissible singles=%d compatible pairs=%d"%(n,count,single,pair))
