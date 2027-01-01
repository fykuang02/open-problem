"""Exact finite tests for the Young-diagram bridge proof. Standard library only."""
from collections import Counter
from itertools import combinations, product
from math import comb, factorial

def part(z,L):
    return tuple(q for i,j in enumerate(sorted(z, reverse=True),1)
                 if (q:=j-L+i)>0)

def transpose(a):
    return tuple(sum(x>=i for x in a) for i in range(1,max(a,default=0)+1))

def moves(a):
    ans=set()
    for i,x in enumerate(a+(0,)):
        if not i or a[i-1]>x:
            ans.add(a[:i]+(x+1,)+a[i+1:])
        if x and (i+1==len(a) or a[i+1]<x):
            ans.add(a[:i]+((x-1,) if x>1 else ())+a[i+1:])
    return ans

def split(a,k):
    r=(a+(0,)*k)[:k]
    b=a[k:]
    c=(transpose(b)+(0,)*k)[:k]
    d=tuple(x-k for x in b if x>k)
    return r,c,d

def merge(r,c,d):
    b=transpose(tuple(x for x in c if x)+transpose(d))
    return tuple(x for x in r if x)+b

def verify(N):
    states=edges=0
    for L in range(1,N+1):
        for z0 in combinations(range(2*L),L):
            z=set(z0)
            a=part(z,L)
            states+=1
            d=sum(j>=L for j in z)
            assert d==sum(x>=i for i,x in enumerate(a,1))
            assert len(a)==L-min(set(range(2*L))-z)
            assert max(a,default=0)==max(z)+1-L
            adj={part(z^{i,i+1},L) for i in range(2*L-1) if (i in z)!=(i+1 in z)}
            ma=moves(a)
            assert adj=={q for q in ma if len(q)<=L and max(q,default=0)<=L}
            assert len(ma)==1+2*len(set(a))
            assert len(ma)-len(adj)==int(len(a)==L)+int(max(a,default=0)==L)
            for k in range(min(3,L)+1):
                r,c,g=split(a,k)
                assert merge(r,c,g)==a
                assert (not g)==(d<=k)
                assert 0<=len(set(a))-len(set(g))<=2*k
                for q in adj:
                    u,v,w=split(q,k)
                    changed=sum(abs(i-j) for i,j in zip(r+c,u+v))
                    assert (changed==1 and w==g) or (changed==0 and w in moves(g))
            edges+=len(adj)
    print('spin states',states,'directed transitions',edges,'through L =',N)
    walks=Counter({():1})
    for m in range(13):
        assert walks[()]==(0 if m%2 else factorial(m)//(2**(m//2)*factorial(m//2)))
        nxt=Counter()
        for a,w in walks.items():
            for q in moves(a):nxt[q]+=w
        walks=nxt
    for m in range(0,13,2):
        allpaths=list(product((-1,1),repeat=m))
        for level in range(1,7):
            actual=sum(1 for p in allpaths if sum(p)==0 and max(sum(p[:i]) for i in range(m+1))>=level)
            assert actual==comb(m,m//2+level)
    print('vacuum return counts and reflected scalar walks through 12 steps passed')

if __name__=='__main__':verify(7)
