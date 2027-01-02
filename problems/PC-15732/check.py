"""Finite triangular and honeycomb tori. Exact edge pulse propagator.
The solver evolves the shunted phase model only. No eGPE parameters are fitted.
"""
import numpy as np
from math import log,exp,tanh,pi,sqrt
rng=np.random.default_rng(15732)

def geometry(L,honey):
    cell=lambda x,y:(x%L)+L*(y%L)
    edges=[]
    for j in range(L):
        for i in range(L):
            a=cell(i,j)
            if honey:
                edges.extend([(2*a,2*cell(x,y)+1) for x,y in ((i,j),(i-1,j),(i,j-1))])
            else:
                edges.extend([(a,cell(x,y)) for x,y in ((i+1,j),(i,j+1),(i+1,j-1))])
    N=L*L*(1+honey)
    tree=[[] for _ in range(N)]
    def link(i,j):
        assert (i,j) in edges or (j,i) in edges
        tree[i].append(j)
        tree[j].append(i)
    if honey:
        for i in range(L*L):link(2*i,2*i+1)
    def quad(x,y,R):
        if R==1:return
        s=R//2
        for a in (x,x+s):
            for b in (y,y+s):quad(a,b,s)
        u=x+s-1
        v=y+s-1
        for a,b,c,d in ((u,v,u+1,v),(u,v,u,v+1),(u+1,v,u+1,v+1)):
            i=cell(a,b)
            j=cell(c,d)
            if honey:link(2*i+1,2*j)
            else:link(i,j)
    quad(0,0,L)
    assert sum(map(len,tree))==2*(N-1)
    D=np.full((N,N),-1,int)
    for root in range(N):
        D[root,root]=0
        order=[root]
        for x in order:
            for y in tree[x]:
                if D[root,y]<0:
                    D[root,y]=D[root,x]+1
                    order.append(y)
        assert len(order)==N
    parent=[(x,y) for x in order for y in tree[x] if D[root,y]>D[root,x]]
    return N,D,np.array(edges).T,parent

for honey in [0,1]:
    for L in [4,8,16]:
        N,D,(x,y),parent=geometry(L,honey)
        S=D[x,y].sum()
        assert D.max()<= (6*L-5 if honey else 3*(L-1))
        n=4096
        theta=rng.uniform(-pi,pi,(N,n))
        print('honeycomb' if honey else 'triangular','L',L,'diameter',D.max(),'stretch sum',S,'A95',round(log(80*S),5))
        for A in (0,log(L),log(80*S)):
            m=np.zeros_like(theta)
            for i,j in parent:
                delta=theta[j]-theta[i]
                m[j]=m[i]+2*np.arctan(exp(-A)*np.tan(delta/2))
            com=np.abs(np.exp(1j*m).mean(axis=0))**2
            E=np.zeros(n)
            for i,j in zip(x,y):
                E+=1-np.cos(m[i]-m[j])
            b=tanh(A/2)
            target=np.mean(b**D)
            expect=np.sum(1-b**D[x,y])
            print('A, mean M2, exact M2, mean E, exact E, fraction E<1/2',
                  *[round(q,6) for q in (A,com.mean(),target,E.mean(),expect,np.mean(E<.5))])
            for u,v in ((com,target),(E,expect)):
                assert abs(u.mean()-v)<8*u.std()/sqrt(n)+.002
            if A>log(L)+.1:
                assert expect<=.02500001 and np.mean(E<.5)>.95
