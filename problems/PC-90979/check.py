"""Small deterministic tests of the Schur path expansion."""
from math import ceil, log
from functools import lru_cache
from collections import Counter

def inverse(A):
    n=len(A)
    X=[list(r)+[float(i==j) for j in range(n)] for i,r in enumerate(A)]
    det=1
    for i in range(n):
        a=X[i][i]
        assert abs(a)>1.e-10
        det*=a
        X[i]=[v/a for v in X[i]]
        for k in range(n):
            if k!=i:
                b=X[k][i]
                X[k]=[v-b*w for v,w in zip(X[k],X[i])]
    return det,[r[n:] for r in X]

def example(n,E):
    A=[[0j]*n for _ in range(n)]
    for i in range(n):
        A[i][i]=complex(0.2*i-0.3,1.5+i/7)
    for a,b in E:
        A[a][b]=[1,1j,0.6+0.8j][(a+2*b)%3]
        A[b][a]=A[a][b].conjugate()
    nei=[{j for j in range(n) if j!=i and A[i][j]} for i in range(n)]
    nodes=frozenset(range(n))
    @lru_cache(None)
    def reduced(T):return inverse([[A[i][j] for j in sorted(T)] for i in sorted(T)])
    count=runs=0
    for start in range(n):
        row=[0j]*n
        tally=Counter()
        def walk(seq,rem,product,pivots):
            nonlocal count,runs
            v=seq[-1]
            i=sorted(rem).index(v)
            z=reduced(rem)[1][i][i]
            piv=pivots+[z]
            term=product*z
            row[v]+=term
            count+=1
            m=len(seq)
            q=sum(len(nei[x])>=3 for x in seq[1:])
            tally[m,q]+=1
            assert tally[m,q]<=8*7**q
            l=m
            while l>1 and len(nei[seq[l-1]])<=2:l-=1
            if l<m:
                group=seq[l:]
                out=rem-{v}
                for x in group[:-1]:assert not (nei[x]&out)
                u=group[-1]
                r=reduced(out)[1]
                ss=sorted(out)
                shift=sum(A[u][a]*r[i][j]*A[b][u]
                          for i,a in enumerate(ss) for j,b in enumerate(ss))
                chain=[[A[a][b] for b in group] for a in group]
                chain[-1][-1]-=shift
                D,C=inverse(chain)
                val=1
                for g in piv[l:]:val*=g
                assert abs(D*val-1)<1.e-10
                assert abs(abs(C[0][-1]*D)-1)<1.e-10
                runs+=1
            for w in nei[v]&rem:
                walk(seq+[w],rem-{v},-term*A[v][w],piv)
        walk([start],nodes,1,[])
        assert max(abs(x-y) for x,y in zip(row,reduced(nodes)[1][start]))<1.e-10
    print('N paths runs',n,count,runs)

for n in (4,7,10):
    cycle=[(i,(i+1)%n) for i in range(n)]
    example(n,cycle)
    example(n,cycle+[(0,n//2)])
    if n>5:example(n,cycle+[(0,n//2),(1,n-2)])
for w in (0.5,1.,4.):
    for p in (1.,1.5,1.9):
        t=(p+2)/2
        R=max(1,1/w)
        B=16*R**2+6*R*(2/(2-t))**(1/t)
        gamma=min(w*w,1)*(2-p)/(16384*p*p)
        L=ceil(2*(log(7*B*B)+gamma)/gamma)
        assert (log(7*B*B)+gamma)/L<=gamma/2
        print("W p sufficient length",w,p,L)
