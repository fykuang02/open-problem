"""Toy K4,4 with one exterior vertex on each shore.
Check the operator directly, including the contributions on unequal cuts.
"""
from fractions import Fraction as Q
from itertools import permutations
X=list(permutations(range(4)))
def cut(x):
    return x[3],x.index(3)
def mean(x):
    return sum(x,Q(0))/len(x)
def inner(f,g):
    return mean([x*y for x,y in zip(f,g)])
def groups(x):
    return [i for i,y in enumerate(X) if cut(y)==cut(x)]
def cycles(x,y):
    left=set(range(4))
    while left:
        i=left.pop()
        e=[i]
        j=y.index(x[i])
        while j!=i:
            left.remove(j)
            e.append(j)
            j=y.index(x[j])
        if len(e)>1 and 3 not in e and all(x[a]!=3 for a in e):
            yield e
def M(f):
    out=[]
    for i,x in enumerate(X):
        row=[]
        for j,y in enumerate(X):
            choices=[(list(x),list(y))]
            for e in cycles(x,y):
                add=[]
                for xx,yy in choices:
                    u,v=xx[:],yy[:]
                    for a in e:
                        u[a],v[a]=v[a],u[a]
                    add.append((u,v))
                choices.extend(add)
            row.append(f[i]-f[j]-mean([f[X.index(tuple(u))]-f[X.index(tuple(v))]
                                        for u,v in choices]))
        out.append(mean(row))
    return out
def weight(i,j):
    return (i+1)*(j+1)**2 if i<3 and j<3 else 0
F=[sum(weight(i,j) for i,j in enumerate(x)) for x in X]
W=[f-mean([F[j] for j in groups(x)]) for x,f in zip(X,F)]
C=inner(W,W)
mf=M(F)
m1,m2=inner(F,mf),inner(mf,mf)
areas=[]
for x in X:
    for y in X:
        areas.append(sum(sum(weight(i,x[i])-weight(i,y[i]) for i in e)**2
                         for e in cycles(x,y)))
assert m1==mean(areas)/2
assert 0<m1<m1*m1/m2<C
assert M(W)==mf
assert m1>=mean([Q(len(groups(x)),len(X))*v*v for v,x in zip(W,X)])
m2f=M(mf)
m3,m4=inner(mf,m2f),inner(m2f,m2f)
L2=(m4*m1*m1-2*m3*m1*m2+m2**3)/(m2*m4-m3*m3)
assert m1*m1/m2<=L2<=C
print('cycle contribution, first and second projection, variance')
print(m1,m1*m1/m2,L2,C)
print('all 576 ordered pairs checked')
