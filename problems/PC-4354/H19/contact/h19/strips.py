"""Finite regression tests of the strip lifts in DISK.md.

All computations are integral. Test cut locations are rational fractions
of a turn with prime denominator 43, avoiding cuts exactly on a layer.
"""
from math import gcd
from itertools import product

def check(ok):
    if not ok:raise ArithmeticError('strip lift')

def bezout(a,b):
    if b==0:return (a,0)
    q,r=divmod(a,b)
    u,v=bezout(b,r)
    return v,u-q*v

def verify(L,A,B,start,stop):
    g=gcd(A,B)
    a,b=A//g,B//g
    t=a*a+b*b
    p,q=bezout(a,b)
    check(p*a+q*b==1)
    D=43*L
    def bucket(m):
        j,r=divmod(43*g*m-start*L,D)
        return 2*j+int(r>(stop-start)*L)
    first=start*L//(43*g)+1
    def proj(x,y):return x%L,y%L
    reps={}
    for m in range(first,first+L):
        x,y=m*p,m*q
        h=(-b*x+a*y)//t
        for j in range(-h,-h+L):
            X,Y=x-j*b,y+j*a
            u=-b*X+a*Y
            check(0<=u<L*t and a*X+b*Y==m)
            reps[proj(X,Y)]=(X,Y,m,u)
    check(len(reps)==L*L and bucket(first-1)<0 and bucket(first+L)>=2*g)
    tests=double=tangent=0
    for x,y,m,u in reps.values():
        for dx,dy in [(1,0),(0,1)]:
            X,Y,M,U=reps[proj(x+dx,y+dy)]
            retained=(bucket(m)==bucket(M) and (X-x,Y-y)==(dx,dy))
            jump=abs(bucket(m)-bucket(m+a*dx+b*dy))
            cut=not 0<=u-b*dx+a*dy<L*t
            check(retained==(jump==0 and not cut))
            tests+=1
            tangent+=cut
            double+=jump>1
    check(tangent<=2*L)
    return tests,double

def main():
    total=wrap=count=0
    for L in range(3,11):
        for A,B in product(range(-(L//2),L//2+1),repeat=2):
            if A==B==0:continue
            for lower,upper in [(1,2),(2,17),(7,29),(1,42)]:
                edges,doubles=verify(L,A,B,lower,upper)
                total+=edges
                wrap+=doubles
                count+=1
    check(wrap>0)
    print('Strip lifts',count,'forward edges',total,'multiple crossings',wrap,'PASS')

if __name__=='__main__':main()
