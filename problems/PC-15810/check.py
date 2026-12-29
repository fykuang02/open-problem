import itertools,numpy as np
# All four virtual bits per site. Sum the seven internal bits of a 2 by 3 grid.
sites=list(itertools.product(range(2),range(3)))
legs=lambda i,j: [(0,i,j),(1,i,j+1),(0,i+1,j),(1,i,j)]
outer=[(0,0,j) for j in range(3)]+[(1,i,3) for i in range(2)]+[(0,2,j) for j in (2,1,0)]+[(1,i,0) for i in (1,0)]
inner=sorted({e for s in sites for e in legs(*s)}-set(outer))
N=len(outer)
bit=(np.arange(2**(N+len(inner)))[:,None]>>np.arange(N+len(inner)))%2
w=np.ones(len(bit))
for s in sites:
    a,b,c,d=bit[:,[(outer+inner).index(e) for e in legs(*s)]].T
    w*=1+.2*a+.4*b*c+.5*b*d+.7*a*c*d
G=w.reshape(-1,2**N).sum(axis=0)
F=-np.log(G/sum(G))
z=np.arange(2**N)
peak=0.
def amp(v,i):return np.sqrt(G[v^(1<<i)]/G[v])
for x,y in itertools.combinations(range(N),2):
    a=z^(1<<x);b=z^(1<<y);c=a^(1<<y)
    p=amp(b,x)/amp(z,y)
    q=amp(z,x)/amp(a,y)
    err=np.max(np.abs(np.log(p/q)+F[c]+F[z]-F[a]-F[b]))
    assert err<1e-13
    peak=max(peak,np.max(np.abs(p-q)))
assert peak>.001
v=F[0]+np.zeros_like(F)
for x in range(N):
    prev=0.
    for r in range(N//2+1):
        mask=sum(1<<j for j in range(x) if min(x-j,N-x+j)<=r)
        t=z&mask
        cur=F[t|(z&(1<<x))]-F[t]
        v+=cur-prev
        prev=cur
assert np.max(abs(v-F))<1e-12
print("boundary strings",len(z),"internal choices",2**len(inner))
print("largest commutator entry %.7f"%peak)
print("mixed log ratios and cyclic interval reconstruction verified")
