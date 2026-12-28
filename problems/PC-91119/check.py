"""PC-91119. Test the order-three hopping and second-order band shift.
Python 3 standard library. Coefficients in the test use pi-scaled costs.
"""
from math import log,pi,sin,cos,fsum
from collections import defaultdict

def apply(x,ops):
    s=1
    for j,created in ops:
        if ((x>>j)&1)==created:return None
        if (x & ((1<<j)-1)).bit_count()&1:s=-s
        x^=1<<j
    return x,s

def test(L):
    N=L//2
    vac=sum(1<<j for j in range(0,L,2))
    def flip(x,i):
        i%=L
        j=(i+1)%L
        if (x>>i)&1:return apply(x,[(i,0),(j,1)])
        return apply(x,[(j,0),(i,1)])
    def p3(x):
        for i in range(L):
            b=[(i+k)%L for k in [0,1,3,4]]
            # c0^* c4^* c3 c1 and adjoint
            for ops in [[(b[1],0),(b[2],0),(b[3],1),(b[0],1)],
                        [(b[0],0),(b[3],0),(b[2],1),(b[1],1)]]:
                val=apply(x,ops)
                if val:yield val
    def V(j):
        return -log(1-(sin(pi/L)/sin(pi*j/L))**2)
    def W(j):return -log(sin(pi*j/L))
    def H(x):
        C=[i for i in range(L) if x>>i&1]
        return fsum(W(i-j) for i in C for j in C if j<i)
    base=H(vac)
    d=sum(V(j)*(.5 if j==N else 1) for j in range(2,N+1,2))
    E=2*d+V(3)
    F=E+V(3)-V(6)
    assert abs(H(flip(vac,0)[0])-base-d)<1e-10
    b=list(p3(vac))
    assert len(b)==L==len(set(y for y,h in b))
    assert all(abs(H(y)-base-E)<1e-10 for y,h in b)
    paths=defaultdict(list)
    orbit=[flip(vac,i) for i in range(0,L,2)]
    for i,(x,h) in enumerate(orbit):
        a=list(p3(x))
        assert len(a)==L-6
        for y,s in a:paths[y].append((i,s*h))
    diag=sum(1/(H(y)-base) for y,_ in b)
    row=[0.]*N
    row[0]=diag
    for y,entries in paths.items():
        assert len(entries)<=2
        for i,h in entries:
            if i!=0:continue
            for j,r in entries:
                row[j]-=h*r/(H(y)-base-d)
    def cost(j):return (-1)**j*(V(j+3)-V(j))
    D=6/E+sum(cost(j)/(E*(E+cost(j))) for j in range(2,L-4))
    vals=[]
    for i in range(N):
        t=2*pi*i/N
        direct=sum(v*cos(j*t) for j,v in enumerate(row))
        formula=D-2*cos(3*t)/F
        assert abs(formula-direct)<1e-8 and formula>1
        vals.append(formula/4)
    print(L,len(paths),round(min(vals),7),round(vals[N//2],7))

print("L distinct_intermediates min_coefficient edge_coefficient")
for L in [12,14,16,18,20,24,30,44,60]:test(L)
