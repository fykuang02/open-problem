from fractions import Fraction as F
from math import gcd, comb
from itertools import product, combinations
from functools import lru_cache
@lru_cache(None)
def f(L,s):
    return sum(comb(L,j)*comb(L+s-j-1,L-1) for j in range(min(L,s)+1))
def test(mmax):
    a=F(141,50)
    for m in range(1,mmax):
        for d in range(1,m+1):
            if m%d:continue
            r=m//d
            for q in range(2*r,3*r):
                W=3*(q+r)
                n=W*d//3
                bound=max(a**n,3*(a**n-F(5,2)**n))
                for c in range(d%3,W,3):
                    for p in range((-d*q-2*c*q)//(2*W), (3*m-d*q-2*c*q)//(2*W)+1):
                        if gcd(q,p)!=1:continue
                        T=d*q+2*(W*p+c*q)
                        if T<0 or T>3*m:continue
                        E=n-(W*p+c*q)
                        S=W*d-m-E
                        j=(d-c)//3-p
                        assert E==c*r+j*W and 0<E<=S
                        h=gcd(r,j)
                        L=m//h
                        if L==1:
                            assert d==1 and c==4 and E==4*r
                            R=f(m,S)
                        else:
                            R=comb(S//L+h-1,h-1)*f(L,E//h)**h
                        factor=3 if min(n+2*(W*p+c*q),n-2*(W*p+c*q+d*q))<0 else 6
                        if bound*r<factor*W*R:
                            yield (W,c,d,p,q,r,E,bound)

def count(W,c,d,p,q,b,E,central):
    # Choose all north inputs of the fixed matching. Follow its non-stay
    # paths to determine all remaining edges and then trace the complement.
    sites = list(combinations(range(W),b))
    N = W*d
    dest = [(j*W+i,j*W+(i+1)%W,((j+1)%d)*W+(i-c*(j==d-1))%W)
            for j in range(d) for i in range(W)]
    total = 0
    for word in product(sites,repeat=d):
        steps = []
        for j, start in enumerate(word):
            stop = (word[j+1] if j+1<d else
                    tuple(sorted((x+c)%W for x in word[0])))
            row = [0]*W
            for i,x in enumerate(start):
                end = start[i+1] if i+1<b else W+start[0]
                a = next((y for y in range(x,end) if y%W in stop),None)
                if a is None:
                    break
                for y in range(x,a):
                    row[y%W] = 1
                row[a%W] = 2
            else:
                steps.extend(row)
                continue
            break
        if len(steps)<N or steps.count(1)!=E:
            continue
        other = [[] for _ in range(N)]
        for i,e in enumerate(steps):
            for u in range(3):
                if u!=e:
                    other[dest[i][u]].append((i,u))
        seen=set()
        h=k=0
        for i in range(N):
            if i in seen:
                continue
            u=(steps[i]+1)%3
            de=dn=0
            while i not in seen:
                seen.add(i)
                x,y=other[dest[i][u]]
                j,v=x if y==(i,u) else y
                de+=(u==1)-(v==1)
                dn+=(u==2)-(v==2)
                i,u=j,3-steps[j]-v
            if de==dn==0:
                h+=1
            else:
                k+=1
                if not central and (abs(dn)!=d*q or de*d*q!=dn*(W*p+c*q)):
                    break
        else:
            if central:
                assert k%2==0
                total+=comb(k,k//2)*(1<<h)
            elif k in (1,3):
                total+=(1 if k==1 else 2)*(1<<h)
    return total

a = F(141,50)
assert (a**3/(9*F(5,4)**4))**68*(1-(F(5,2)/a)**204)>4
exceptions = list(test(68))
assert len(exceptions)==9
for W,c,d,p,q,r,E,B in exceptions:
    D = count(W,c,d,p,q,r,E,False)
    if 3*D > B:
        assert d==1 and W in (9,18)
        B=count(W,c,d,p,q,W//3,W*d//3,True)
    print("W c d p q r | C210-C300 | floor of central lower bound",
          W,c,d,p,q,r,D,int(B))
    assert 3*D <= B
