"""Check the edge deformation, the log-density curvature and the window identity."""
from math import log,exp,sqrt
import numpy as np
rng=np.random.default_rng(91700)
for r in (2,3,4,5,8,16,64):
    # Star oscillation sum for a planar square sup-norm ball.
    edges={}
    for i in range(-r-1,r+2):
        for j in range(-r-1,r+2):
            for di,dj in [(1,0),(0,1)]:
                v=(i,j)
                w=(i+di,j+dj)
                t=min(1.,log(1+min(max(map(abs,v)),max(map(abs,w))))/log(r))
                for pt in (v,w):edges.setdefault(pt,[]).append(t)
    assert max(edges[(0,0)])==0 and min(edges[(r,0)])==1
    S=sum((max(y)-min(y))**2 for y in edges.values())
    assert S<=8*(1+log(r))/log(r)**2+1e-10
    print("r",r,"oscillation sum",round(S,6))
# Check the full magic density via a weighted Laplacian minor on periodic squares.
for side in (7,9,11):
    r=(side-1)//2
    N=side**2
    dist=lambda i:max(min(i%side,side-i%side),min(i//side,side-i//side))
    E=[(i,j) for i in range(N) for j in ((i+side)%N,(i//side)*side+(i+1)%side)]
    B=np.zeros((N,len(E)))
    for l,(i,j) in enumerate(E): B[i,l],B[j,l]=1.,-1.
    A=abs(B)
    phi=np.array([min(1.,log(1+min(dist(i),dist(j)))/log(r)) for i,j in E])
    b=np.full(N,2.5)
    b[r]-=.5
    D=sum(b[i]*np.ptp(phi[A[i]>0])**2 for i in range(N))/4
    def density(y):
        x=np.exp(y)
        minor=(B[:-1]*x)@B[:-1].T
        sign,l=np.linalg.slogdet(minor)
        assert sign>0
        return y.sum()+l/2-b@np.log(A@x),log((A@x)[r]/(A@x)[0])
    for _ in range(8):
        y=rng.normal(size=len(E))
        h=.02
        mid,z=density(y)
        lo,_=density(y-h*phi)
        hi,z1=density(y+h*phi)
        assert (lo+hi-2*mid)/h**2 >= -D-1e-8
        assert abs(z1-z-h)<1e-12
        for n in (2,30,300):
            assert abs(min(1.,exp(z)/n)-sqrt(exp(z)/n)*exp(-abs(z-log(n))/2))<1e-12
    print("torus side",side,"curvature and root tilt checks passed")
