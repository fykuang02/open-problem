"""Exact four-site cavity dynamics. NumPy quadrature of the response budget."""
import numpy as np
from itertools import permutations
rng=np.random.default_rng(3044)
L=10
nodes=[(4,4,4),(5,4,4),(5,5,4),(4,5,4)]
es=[(0,1),(1,2),(2,3),(3,0)]
active=set(nodes)
fixed=[(i,j,k) for i in range(L) for j in range(L) for k in range(L) if (i,j,k) not in active]
arr=np.zeros((L,L,L),int)
for x,a in zip(fixed,rng.permutation([0]*249+[1]*299+[2]*448)):
    arr[x]=a
states=sorted(set(permutations([0,1,2,2])))
n=len(states)
def energy(s):
    for x,a in zip(nodes,s): arr[x]=a
    assert np.all(np.bincount(arr.ravel())==[250,300,450])
    occ=(arr>0).astype(int)
    nb=sum(np.roll(occ,h,axis=i) for i in range(3) for h in (-1,1))
    return int((((nb-np.array([0,3,5])[arr])**2)*occ).sum())
H=np.array([energy(s) for s in states])
T=2.
p=np.exp(-(H-H.min())/T)
p=p/p.sum()
A=np.zeros((n,n))
moves=[]
for x,s in enumerate(states):
    row=[]
    for i,j in es:
        t=list(s)
        t[i],t[j]=t[j],t[i]
        y=states.index(tuple(t))
        if y==x: continue
        c=min(1.,np.exp((H[x]-H[y])/T))/3
        A[x,x]+=c
        A[x,y]-=c
        row.append((y,c,{i,j},abs(H[y]-H[x])<7))
    moves.append(row)
assert np.allclose(p[:,None]*A,A.T*p)
root=np.sqrt(p)
lam,V=np.linalg.eigh(root[:,None]*A/root)
def P(s):
    return ((V*np.exp(-lam*s))@V.T)*root/root[:,None]
F=(np.array(states)[:,:,None]==np.array([1,2])).reshape(n,8).astype(float)
F-=p@F
dot=lambda x,y:(p[:,None]*x*y).sum()
norm=dot(F,F)
g=np.zeros_like(F)
# Keep i and its clockwise neighbor free, freeze other sites.
for i in range(4):
    for x in range(n):
        sel=np.array([all(s[j]==states[x][j] for j in {0,1,2,3}-{i,(i+1)%4}) for s in states])
        g[x,2*i:2*i+2]=(p[sel]@F[sel,2*i:2*i+2])/p[sel].sum()
pR=dot(g,g)/norm
kR=dot(g,A@g)/norm
def marker(x,e,w=3.):
    # Probability of the first two reversed jumps being in the window.
    val=0.
    for y,c,a,low in moves[x]:
        if not low or not e&a: continue
        b1,b2=A[x,x],A[y,y]
        q=(np.exp(-b2*w)-np.exp(-b1*w))/(b1-b2) if abs(b1-b2)>1e-10 else w*np.exp(-b2*w)
        prob=1-np.exp(-w*b1)-b1*q
        for z,h,d,ok in moves[y]:
            if ok and a!=d and a&d: val+=c/b1*h/b2*prob
    assert 0<=val<=1
    return val
trans=[(x,y,c,e,marker(x,e)) for x,row in enumerate(moves) for y,c,e,_ in row]
a,b=np.polynomial.legendre.leggauss(64)
for t in (1.,10.,60.):
    Q=dot(F,P(t)@F)/norm
    distant=prop=ext=other=0.
    for u,w in zip(a,b):
        v=P(t*(u+1)/4)@F
        for x,y,c,e,M in trans:
            d=((v[y]-v[x])**2).reshape(4,2).sum(axis=1)
            wt=p[x]*c*w*t/(4*norm)
            distant+=wt*sum(d[j] for j in range(4) if not e<={j,(j+1)%4})
            prop+=wt*M*d.sum()
            far=sum(d[j] for j in range(4) if j not in e)
            if far>=.05*d.sum() and d.sum()**2>=2*(d*d).sum(): ext+=wt*(1-M)*d.sum()
            else: other+=wt*(1-M)*d.sum()
    lower=4*max(pR-np.sqrt(pR*Q),0)**2/(t*kR)
    assert abs(1-Q-prop-ext-other)<1e-10 and distant>=lower-1e-11
    print("t",t,"loss, marked, fresh extended, unresolved, distant, bound",*[round(h,8) for h in (1-Q,prop,ext,other,distant,lower)])
