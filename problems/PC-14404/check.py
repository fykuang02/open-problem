"""Phases in units pi/(3L), all tests use integers."""
import random
from itertools import product
rng=random.Random(14404)
for L in (12,24,36):
    sites=list(product(range(L),range(5)))
    mod=6*L
    def shift(i,n):
        return ((i[0]+n)%L,i[1])
    def flip(i):
        return (-i[0]%L,4-i[1])
    def links(f,h):
        H={}
        for i in sites:
            x,y=i
            for j,p in ((shift(i,1),3*f),((x,(y+1)%5),L*x+3*L*h*(y==4))):
                H[i,j]=p%mod
                H[j,i]=-p%mod
        return H
    for f,h in product((0,1),repeat=2):
        H=links(f,h)
        B=links(f,h+1)
        for (i,j),p in H.items():
            u,v=shift(i,3),shift(j,3)
            assert B[u,v]==(p+3*L*(v[1]-u[1]))%mod
            u,v=flip(i),flip(j)
            assert H[u,v]==(p+f*6*(v[0]-u[0]))%mod
            assert (5*(j[0]-i[0]))%12 in ((5,7) if i[0]!=j[0] else (0,))
    n=5*L//6
    def U(state):
        c,a=state
        d=tuple(sorted(shift(i,3) for i in c))
        return d,(a+3*L*sum(i[1] for i in d))%mod
    def J(state,f):
        c,a=state
        d=tuple(sorted(flip(i) for i in c))
        return d,(a+6*f*sum(i[0] for i in d))%mod
    for _ in range(100):
        c=tuple(sorted(rng.sample(sites,n)))
        state=(c,0)
        assert U(U(state))==(tuple(sorted(shift(i,6) for i in c)),0)
        for f in (0,1):
            assert J(J(state,f),f)==state
            assert J(U(J(U(state),f)),f)==(c,3*f*L)
    print("L, particles, directed links, many-particle checks",L,n,len(H),100)
