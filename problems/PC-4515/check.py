"""Certify the two strict sign tables and test a nonsymmetric template."""
from itertools import product
from fractions import Fraction as F
from math import prod
# After multiplying by a, differences have degree at most three.
# Agreement at these four distinct values proves the identities.
samples=[F(i,5) for i in range(1,5)]
G={}
for a in samples:
    k=(1+a)/(3*a)
    for bits in product((0,1),repeat=4):
        r,s,t,w=bits
        u=a*r
        v=a*t
        x=u+(1-a)*s
        y=v+(1-a)*w
        loss=3*k*a*(x+y)-2*(a*(u+v)+x*y)-6*(k-1)*u*v
        G.setdefault(bits,[]).append(loss)
    vals=[F(0),a,F(1)]
    H=[2*(vals[i]+vals[j])+6*(k-1)*vals[i]-3*k*a
       for i in range(3) for j in range(i,3)]
    assert H==[-1-a,-(1-a),1-a,1-a,3*(1-a),(2-a-a*a)/a]
witness=set(zip(*[(1-a*a,4*a*(1-a),a*(1-a),(1-a)*(2*a+1),
                   1-a,3*a*(1-a),(1-a)**2) for a in samples]))
zeros={'0000','1010','1111'}
for b,v in G.items():
    if ''.join(map(str,b)) in zeros:
        assert not any(v)
    else:
        assert tuple(v) in witness
print("16 corner identities, 6 pair identities")
u=[F(i,100) for i in (1,2,4)]
c=[F(i,10) for i in (3,4,5)]
for cos,sin in [(1,0),(F(4,5),F(3,5))]:
    probs=[[u[i],cos*c[i],sin*c[i],1-u[i]-c[i]*(sin+cos)] for i in range(3)]
    assert min(map(min,probs))>=0
    p=[0]*3
    w=[0]*3
    r=0
    for z in product(range(4),repeat=3):
        mass=prod(probs[i][x] for i,x in enumerate(z))
        edge=lambda x,y:x==0 or y==0 or x==y and x in (1,2)
        A=[edge(z[i-1],z[i-2]) for i in range(3)]
        for i in range(3):
            p[i]+=mass*A[i]
            w[i]+=mass*(not A[i])*A[i-1]*A[i-2]
        r+=mass*all(A)
    for i in range(3):
        j,l=i-1,i-2
        assert p[i]==c[j]*c[l]+u[j]+u[l]-u[j]*u[l]
        assert w[i]==u[i]*(1-p[i])
    assert r==prod(c)*(cos**3+sin**3)+sum(u[i]*(c[i-1]*c[i-2]+u[i-1]) for i in range(3))-2*prod(u)
    print("split weights",cos,sin,"triple mass",r)
