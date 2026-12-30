"""Exact finite identities for the threshold proof. No probabilistic inputs."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, prod, factorial


def check(x):
    if not x:
        raise ArithmeticError("failed finite B5 identity")


def contrast():
    # Multilinear Taylor ring of z1,z2,w1,w2, all individual squares zero.
    def add(*args):
        keys=set().union(*(a.keys() for a in args))
        return {i:sum(a.get(i,0) for a in args) for i in keys}

    def scale(a,c):
        return {i:u*c for i,u in a.items()}

    def times(a,b):
        p=Counter()
        for i,u in a.items():
            for j,v in b.items():
                if not i&j:
                    p[i|j]+=u*v
        return dict(p)

    def invpower(a,k):
        check(a[0]==1)
        h=add(a,{0:-1})
        acc=out={0:1}
        for j in range(1,5):
            acc=scale(times(acc,h),-(k+j-1)/j)
            out=add(out,acc)
        return out

    def mixed(p,d,b):
        z={0:1,2:-2*b}
        w={0:1,8:-2*b}
        zw={0:1,5:-2,10:-2}
        v=times(invpower(z,d/2),invpower(w,d/2))
        return times(v,invpower(zw,(p-d)/2)).get(15,0)
    count=bad=0
    for p in [Q(1),Q(7,6),Q(1499,1000)]:
        for d in [p,p+Q(1,100),p+1,Q(299,100)]:
            for b in [Q(1),Q(-1),Q(3,5),Q(8,17),Q(0)]:
                diff=mixed(p,d,b)-mixed(p,d,Q(0))
                check(diff==d*d*(p-d)*b*b)
                check(diff<=0 and (diff==0)==(p==d or b==0))
                count+=1
                bad+=diff!=d*d*(d-p)*b*b
    print("spectral contrast",count,"opposite signs rejected",bad)


def stencil():
    # Exact finite signed rule illustrating the degree-13 moment requirement.
    # Translate it off the origin, including in the spectator coordinate.
    x=[Q(i,100) for i in range(1,15)]
    def weights(order):
        w=[]
        for a in x:
            roots=[b for b in x if b!=a]
            den=prod(a-b for b in roots)
            num=prod(-b for b in roots)
            if order:
                num*=-sum(1/b for b in roots)
            w.append(num/den)
        return [sum(c*a**k for a,c in zip(x,w)) for k in range(16)]
    v,d=weights(0),weights(1)
    tests=0
    for i,j,k in product(range(15),repeat=3):
        if i+j+k>14:continue
        check(d[i]*d[j]*v[k]==int((i,j,k)==(1,1,0)))
        tests+=1
    check(d[14]!=0 and d[1]!=0)
    failures=[(i,j,15-i-j)for i in range(16)for j in range(16-i)if d[i]*d[j]*v[15-i-j]!=0]
    check(failures==[(1,14,0),(14,1,0)])
    print("mixed exact through degree 14",tests,"degree 15 failures",failures)
    print("one-variable degree 14 obstruction",d[14]!=0)


def scalarity():
    count=0
    for n in range(1,21):
        for a in [Q(0),Q(1),Q(1,7),Q(7,19),Q(1,2),Q(99,100)]:
            b=[comb(n,k)*a**k*(1-a)**(n-k) for k in range(n+1)]
            check(sum(b)==1)
            check(sum(Q(i,n)*z for i,z in enumerate(b))==a)
            check(sum((Q(i,n)-a)**2*z for i,z in enumerate(b))==a*(1-a)/n)
            count+=1
    print("binomial cone identities",count)


def symmetries():
    vals=list(product((-1,1),repeat=8))
    def overlap(s,n):
        def loc(i,j,k):
            return s[4*i+2*j+k]
        return sum(loc(0,j,k)*loc(1,j,k) for j,k in product((0,1),repeat=2)
                   if n or k==0)
    wrong=0
    for s in vals:
        t=tuple(s[4*i+2*k+j] for i,j,k in product((0,1),repeat=3))
        check(overlap(s,True)==overlap(t,True))
        wrong+=overlap(s,False)!=overlap(t,False)
    check(wrong>0)
    print("four reflected copies",len(vals),"two-copy errors",wrong)


if __name__=='__main__':
    contrast()
    stencil()
    scalarity()
    symmetries()
