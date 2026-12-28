"""Finite checks: homological duality and the covariance normalization."""
from fractions import Fraction as Q
from math import sin,cos,pi
from itertools import product

def generators(graph):
    # Lifted displacements of fundamental cycles of each component.
    data=[]
    seen={}
    for root in graph:
        if root in seen:continue
        seen[root]=(0,0)
        todo=[root]
        out=[]
        while todo:
            a=todo.pop()
            for b,i,j in graph[a]:
                x,y=seen[a]
                if b not in seen:
                    seen[b]=(x+i,y+j)
                    todo.append(b)
                else:
                    X,Y=seen[b]
                    if (x+i,y+j)!=(X,Y):out.append((x+i-X,y+j-Y))
        data.append(out)
    return data

def edge(G,a,b,i,j):
    G[a].append((b,i,j))
    G[b].append((a,-i,-j))

def dualtest(w,h):
    vertices=list(product(range(w),range(h)))
    count=0
    for mask in range(1<<(w*h)):
        def occ(u):return (mask>>(u[0]*h+u[1]))&1
        primal={u:[] for u in vertices}
        dual={u:[] for u in vertices}
        for x,y in vertices:
            a=x,y
            for i,j in [(1,0),(0,1)]:
                b=(x+i)%w,(y+j)%h
                if occ(a) and occ(b):
                    edge(primal,a,b,i,j)
                else:
                    # Face indexed by lower left vertex.
                    edge(dual,((x-j)%w,(y-i)%h),a,j,i)
        blocked=True
        for G in generators(primal):
            if any(not x for x,y in G) or len({Q(y,x) for x,y in G if x})>1:
                blocked=False
        assert blocked==any(x for G in generators(dual) for x,y in G)
        count+=int(blocked)
    print(w,h,"masks",1<<(w*h),"blocked",count)

for w,h in [(3,3),(3,4),(4,3)]:dualtest(w,h)
for L in [3,4,7,12,21]:
    v=Q(4,3)-Q(1,12*L*L)
    g=[v-Q(y*(4*L-y),2*L*L) for y in range(4*L)]
    assert sum(g)==0
    for y in range(4*L):
        assert (2*g[y]-g[y-1]-g[(y+1)%(4*L)])/4 == Q(y==0,L)-Q(1,4*L*L)
    assert L*sum((g[y]-g[y-1])**2 for y in range(4*L))/4==v
    assert min(g)>-v*Q(3,5)
    def cov(x,y):
        return sum(cos(2*pi*(i*x/L+j*y/(4*L)))/
                   (sin(pi*i/L)**2+sin(pi*j/(4*L))**2)
                   for i in range(L) for j in range(4*L) if i or j)/(4*L*L)
    assert max(abs(sum(cov(i,y) for i in range(L))/L-float(g[y]))
               for y in [0,1,L,2*L])<1e-11
    assert 2*(cov(0,0)-cov(1,1))<4
    print("row profile, energy, Fourier covariance and diagonal increment passed",L)
