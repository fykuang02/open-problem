# Exact scaled-integer tests for all 65536 configurations.
L=4
def site(i,j):return i%L+L*(j%L)
edges=[(site(i,j),site(i+u,j+v)) for i in range(L) for j in range(L)
       for u,v in ((1,0),(0,1))]
def bit(s,i):return (s>>i)&1
def bad(s,i,k):return bit(s,i)^bit(s,k)
def boundary(s):return sum(bad(s,i,k) for i,k in edges)
b=[boundary(s) for s in range(1<<16)]
qden=512
scale=512*256
def costs(s):
    diag=scale*b[s]
    raw=scale//qden*b[s]
    wt=0
    n=[0]*16
    for i,k in edges:
        if bad(s,i,k):
            n[i]+=1
            n[k]+=1
            t=s^(1<<i)^(1<<k)
            wt+=1<<(8+b[t]-b[s])
    for i,m in enumerate(n):
        if m in (1,3):
            a=scale*(1<<(8+4-2*m))//256
            diag+=8*a
            raw+=6*scale
            wt+=6*scale*(1<<(8+b[s^(1<<i)]-b[s]))//256
    return diag,raw,wt
badcount=0
for s in range(len(b)):
    d,v,w=costs(s)
    assert 4*w<=3*d
    badcount+=v>d
print('all weighted tests passed, unweighted violations',badcount)
s=sum(1<<site(i,j) for i in range(4) for j in range(4) if (i//2+j)%2)
d,v,w=costs(s)
print('striped witness per site (D, raw, weighted)',d/scale/16,v/scale/16,w/scale/16)
assert d<v
