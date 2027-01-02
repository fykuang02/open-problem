"""Integer geometry at zero tilt and equilibrium/kinematics at finite tilt."""
import numpy as np
from itertools import combinations
sites=[(1,1),(-1,1),(-1,-1),(1,-1)]
small=[]
# Unit of length 1/100
for i,(x,y) in enumerate(sites):
    for t in (1,-1):
        small.append((i,100*x+84*t*x,100*y+63*t*y))
small.append((0,163,16))
a=min((x-u)**2+(y-v)**2 for (_,x,y),(_,u,v) in combinations(small,2))
b=min((x-100*u)**2+(y-100*v)**2 for i,x,y in small for j,(u,v) in enumerate(sites) if i!=j)
print('minimal unrelated squared distances in 1/100 units',a,b)
assert a>=32**2 and b>130**2
P=np.array(sites,dtype=float)
W=P[:,::-1]*np.array([-.6,.8])
for e in (0,1e-2,1e-4,1e-6):
    rows=[]; support=[]; force=np.zeros_like(P)
    for i in range(4):
        j=(i+1)%4
        d=(P[j]-P[i])/2
        row=np.zeros_like(P);row[i]=-d;row[j]=d;rows.append(row.ravel())
        F=.8 if d[0] else .6
        force[i]-=F*d
        force[j]+=F*d
    for i in range(4):
        n=P[i]*[.8,.6]
        if i==0:n+=e*W[0]
        H=np.linalg.norm(n)
        n/=H
        for t,F in [(1,1+H),(-1,1)]:
            row=np.zeros_like(P);row[i]=-t*n;rows.append(row.ravel())
            force[i]-=F*t*n
            support.append((i,P[i]+1.05*t*n))
    force[0]+=e*W[0];support.append((0,P[0]-1.05*W[0]))
    assert np.max(abs(force))<1e-13
    assert all(np.linalg.norm(x-y)>.1 for (_,x),(_,y) in combinations(support,2))
    assert all(np.linalg.norm(x-y)>1.05 for i,x in support for j,y in enumerate(P) if i!=j)
    R=np.array(rows)
    assert np.linalg.matrix_rank(R)==(7 if e==0 else 8)
    row=np.zeros_like(P);row[0]=W[0]
    assert np.linalg.matrix_rank(np.vstack([R,row.ravel()]))==8
    w=W.ravel()
    assert abs(row.ravel()@w-1)<1e-13
    err=np.linalg.norm(R@w)
    assert abs(err-e*np.sqrt(2/(1+e*e)))<1e-13
    print('tilt parameter and residual norm',e,round(err,10))
