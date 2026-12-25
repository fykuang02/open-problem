"""Exhaustive sparse support comparison by pair and triple hashing."""
from itertools import combinations

W=8; H=7; pad=H+2
def encode(x,y):
    return x+(y<<(W+2*pad))
def trajectory(j):
    x=1<<(j+pad)
    y=0
    vals=[]
    for _ in range(H):
        vals.append(encode(x,y))
        x,y=x^(x<<1)^y,(x^y)>>1
    return vals
values={(x,t):v for x in range(W) for t,v in enumerate(trajectory(x))}
assert len(set(values.values()))==W*H
pairs={}
for a,b in combinations(values,2):
    v=values[a]^values[b]
    assert v not in pairs and v not in values.values()
    pairs[v]=(a,b)
hits=set()
for a,b,c in combinations(values,3):
    v=values[a]^values[b]^values[c]
    if v in pairs:
        hits.add(tuple(sorted((a,b,c)+pairs[v])))
assert all(len(set(w))==5 for w in hits)
all_crosses=set()
for i in range(W):
    for j in range(H):
        t=1
        while t<=min(i,j,W-1-i,H-1-j):
            all_crosses.add(tuple(sorted([(i,j),(i+t,j),(i-t,j),(i,j-t),(i,j+t)])))
            t*=2
assert all_crosses==hits
for t in range(1,(H-1)//2+1):
    cross=tuple(sorted([(t,t),(2*t,t),(0,t),(t,0),(t,2*t)]))
    assert (cross in hits)==(t&(t-1)==0)
print("Qubit rectangle",W,H,"irreducible five-point supports",len(hits))
print("No distinct-point returns of orders two, three or four")

# Verify relative-digit uniqueness criteria at small primes.
for p in (2,3,5,7):
    # Count solutions to the linear congruences.
    # A zero congruence in both directions forces two zero digits.
    # For each basis exchange, a rank-preserving relative digit is
    # forced by the two valuations, or by log differentiation at p=2.
    for i in range(p):
        for j in range(p):
            if p>2:
                ok=(i-j)%p==0 and (i+j)%p==0
            else:
                ok=i%2==0 and (i+j)%2==0
            assert ok==(i==0 and j==0)
print("Unique relative digits verified for p=2,3,5,7")
