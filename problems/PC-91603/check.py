import numpy as np
from itertools import product
lam=np.log(4.0)
w=np.array([0.,.5,2.,0.])
d=w@w
def test(m,k):
    def e(i):
        return np.kron(np.eye(2**i),np.kron(np.outer(w,w),np.eye(2**(m-i-1))))
    pair=np.kron(np.eye(2**m),w[:,None])
    p=np.eye(2**(m+1))
    for i in range(m):
        p=(np.eye(len(p))+e(i))@p
    T=pair.T@np.kron(p@p.T,np.eye(2))@pair
    S=sum(e(i) for i in range(m-1))[::2,::2]
    assert np.max(abs(T@S-S@T))<1.e-11*T.max()
    v=np.array([1.])
    for _ in range(m//2):v=np.kron(v,w)
    y=np.linalg.matrix_power(T,k)@v
    z=np.array([(-1)**bits[m//2-1] for bits in product(range(2),repeat=m)])
    avg=(y*z)@y/(y@y)
    if m>4:return
    # Independently trace polygons on a doubled grid of edge midpoints.
    h=4*k
    sides=[]
    for x in (0,2*m):
        for j in range(1,2*h,4):sides.append(((x,j),(x,j+2)))
    for y0 in (0,2*h):
        for j in range(1,2*m,4):sides.append(((j,y0),(j+2,y0)))
    tot=bias=0.
    for mask in range(1<<(m*h)):
        g={}
        def edge(a,b):
            g.setdefault(a,[]).append(b)
            g.setdefault(b,[]).append(a)
        for a,b in sides:edge(a,b)
        for i,j in product(range(m),range(h)):
            x=2*i+1; t=2*j+1
            r=1 if mask>>(i*h+j)&1 else -1
            edge((x,t+1),(x+r,t)); edge((x,t-1),(x-r,t))
        mark=(m-1,h);sgn=0;weight=1.
        while g:
            start=next(iter(g));cur=start;prev=None;area=0;arrow=0
            while True:
                a,b=g.pop(cur)
                nxt=b if a==prev else a
                if cur==mark:arrow=nxt[1]-cur[1]
                area+=cur[0]*nxt[1]-cur[1]*nxt[0]
                prev,cur=cur,nxt
                if cur==start:break
            if arrow:sgn=arrow*(1 if area>0 else -1)
            weight*=d
        tot+=weight;bias+=weight*sgn
    assert abs(tot/(y@y)-1)<1.e-10
    assert abs(avg-bias/tot*np.tanh(lam))<1.e-10
    print(m,h,"signed mean %.9f"%avg,"square-pairing sum agrees")
for m in (2,4,6):test(m,1)
print("commutators pass at widths 2, 4, 6")
