from itertools import product
for m in range(2,101):
    w=(1,1,-1,-1) if m==2 else (-1,)+(1,)*(m-1)
    orbit=set()
    for j in range(len(w)):
        v=w[j:]+w[:j]
        orbit.add(min(v,tuple(-x for x in v)))
    assert len(orbit)==m
print("99 periods modulo reversal checked")
count=0
for z in product(range(2),repeat=8):
    for U in product(range(2),repeat=8):
        for a,b in [(1,2),(7,0)]:
            assert (z[a]^z[b])==((z[a]^U[a])^(z[b]^U[b])^(U[a]^U[b]))
        count+=1
print(count,"weak-cut sign checks on two test bonds")
