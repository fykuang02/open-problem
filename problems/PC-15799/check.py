import numpy as np
from scipy.linalg import eigh
from itertools import permutations
def signs(n):
    return 1-2*((np.arange(1<<n)[:,None]>>np.arange(n))&1)
def defects(s):
    return np.sum(s==np.roll(s,1,axis=1),axis=1)
for m in (6,10,14):
    d=defects(signs(m))
    assert (d==0).sum()==2 and d[d>0].min()==2
    print('m, min positive defects, alternating sectors',m,d[d>0].min(),(d==0).sum())
m=6
d=defects(signs(m))
start=np.flatnonzero(d==0)[0]
amp=0.
for path in permutations(range(m)):
    x=start
    v=1.
    for i in path[:-1]:
        x^=1<<i
        v/=2*d[x]
    amp+=v
print('hexagon no exterior, order-six off-diagonal coefficient',format(amp,'.9f'))
S=signs(m+1)
L=len(S)
z=S[:,:m]
D=np.sum(z*np.roll(z,1,axis=1),axis=1)+S[:,m]*(z[:,0]+z[:,1])
idx=np.arange(L)
for h in (.035,.06,.09,.14):
    H=np.diag(D.astype(float))
    for i in range(m+1):
        H[idx,idx^(1<<i)]-=h if i<m else 25.
    E,V=eigh(H,driver='evd')
    parity=np.sum(V*V[::-1],axis=0)
    u=E[np.where(parity<-.5)[0][0]]-E[0]
    rho=m*h/2
    b=np.sqrt(m)*h/(2*(1-rho))
    t=m*h*h/2*rho**(m-2)/(1-rho)
    assert 0<u<2*t
    w=(V.T@(V[:,0]*z[:,0]))**2
    T=np.r_[0.,np.geomspace(.01,.01/t,50)]
    loss=1-w@np.cos(np.outer(E-E[0],T))
    assert np.all(loss<16*b*b+4*t*T)
    print('h, odd gap, gap/h^6, upper, max loss',*(format(x,'.6g') for x in (h,u,u/h**6,2*t,loss.max())))
