"""Rational wired chain enumeration and a one-dimensional recursive bound."""
from fractions import Fraction as F
from math import sqrt
import sympy as s

def exact(L,rate):
    # -1 denotes a sleeper, positive entries count actives. Always use leftmost active.
    todo=[(1,)*L]; trans={}
    while todo:
        w=todo.pop()
        if w in trans:continue
        x=next((j for j,t in enumerate(w) if t>0),None)
        moves=[]
        if x is not None:
            if w[x]==1:
                v=list(w);v[x]=-1
                moves.append((tuple(v),rate/(1+rate)))
            for y in (x-1,x+1):
                v=list(w);v[x]-=1
                if 0<=y<L:v[y]=abs(v[y])+1
                moves.append((tuple(v),F(1,2)/(1+rate if w[x]==1 else 1)))
        todo.extend(v for v,p in moves)
        trans[w]=moves
    index={w:i for i,w in enumerate(trans)}
    A=s.eye(len(index));B=s.zeros(len(index),L)
    for w,i in index.items():
        for v,p in trans[w]:A[i,index[v]]-=p
        if not trans[w]:
            for j in range(L):B[i,j]=abs(w[j])
    return (A.inv()*B)[0,:]

def bound(L,rate,x,U=frozenset()):
    a=rate/(1+rate);b=1-a
    def hit(y,off):
        A=s.eye(L);v=s.zeros(L,1);v[x]=1
        for i in range(L):
            if i!=x:
                for j in (i-1,i+1):
                    if 0<=j<L:A[i,j]=-F(1,2)*(1 if i in off else b)
        return (A.inv()*v)[y]
    r=z=0
    for y in (x-1,x+1):
        if not 0<=y<L:continue
        h=hit(y,U);r+=b*h/2
        if y not in U:
            z+=b*(1-h)*hit(y,U|{y})*bound(L,rate,y,U|{x})/2
    return a*(1+z)/(1-r)

for rate in [F(1,4),F(1),F(4)]:
    for L in [1,2,3]:
        p=exact(L,rate)
        assert all(bound(L,rate,x)<=p[x] for x in range(L))
    print("rate",rate,"center L=3",p[1],"recursive",bound(3,rate,1))
    b=float(1/(1+rate));a=1-b;t=b/(1+sqrt(1-b*b))
    A=lambda r:a/(1-b*(1-(1-t)/(1+r*(1-t))+t)/2)
    z=b*(1-t)/(2*(2-t))
    old=A(0)*(1+a*t*(1-t))
    def tip(count,tail):
        for j in range(count,0,-1):tail=A(j)*(1+z*tail)
        return A(0)*(1+2*z*tail)
    lower=tip(24,0)
    assert lower>old and tip(24,1)-lower<1e-12
    print("bulk comparison %.10f recursion %.10f"%(old,lower))
