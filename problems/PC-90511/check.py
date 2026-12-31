"""Rational polygon certificate. No band discretization."""
from fractions import Fraction as F
from math import isqrt
def hull(points):
    def half(seq):
        out=[]
        for x,y in seq:
            while len(out)>=2:
                a,b=out[-2]
                c,d=out[-1]
                if (c-a)*(y-b)>(d-b)*(x-a):break
                out.pop()
            out.append((x,y))
        return out[:-1]
    t=sorted(set(points))
    return half(t)+half(t[::-1])
def area(P):
    return sum(x*v-y*u for (x,y),(u,v) in zip(P,P[1:]+P[:1]))*F(1,2)
def edges(P):
    for (x,y),(u,v) in zip(P,P[1:]+P[:1]):
        yield v-y,x-u,x*v-y*u
def calc(n,r):
    k=isqrt(r)
    P=hull([(x,y) for x in range(-k,k+1) for y in {isqrt(r-x*x),-isqrt(r-x*x)}])
    d=max(x+y for x,y in P)
    L=2*(sum(x*x+(d-x)**2<=r for x in range((d+1)//2,k+1))-1)
    face=2*k*d-(k*k+1)//2-2*max(k//2-L,0)
    a=min(F(2*h-k*max(abs(x),abs(y)),abs(x)+abs(y)) for x,y,h in edges(P))
    W=P[:]
    for x,y,h in edges(P):
        c=2*h-a*(abs(x)+abs(y))
        tmp=[]
        for (i,j),(u,v) in zip(W,W[1:]+W[:1]):
            e=c-x*i-y*j
            f=c-x*u-y*v
            if e>=0:tmp.append((i,j))
            if e*f<0:tmp.append((i+e*(u-i)/(e-f),j+e*(v-j)/(e-f)))
        W=tmp
    W=hull(W)
    assert all(t in W or t in P and max(i for i,j in W if j==0)==k for t in [(k,0),(-k,0),(0,k),(0,-k)])
    mv=sum(max(x*i+y*j for i,j in W) for x,y,h in edges(P))
    cap=mv/2-area(W)/4
    assert cap>=0 and int(cap)>=int(F(19,9)*36*(k//6)**2)
    return n,r,face,cap,int(cap)
if __name__=='__main__':
    radii=sorted({x*x+y*y for x in range(61) for y in range(x+1) if 0<x*x+y*y<=3600})
    rows=[calc(i,radii[i-1]) for i in [23,24,25,30,40,60,80,100,120,150,200,250,300,350,400,450,500,600,700,800,900,1000]]
    for n,r,old,val,new in rows:print(n,r,old,val,new)
