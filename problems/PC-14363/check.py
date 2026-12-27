import numpy as np
from scipy.optimize import brentq
from itertools import product
# Synthetic finite tables, NOT the Henon measurements.
tables=[[(.16,.022),(.21,.038)],[(.25,.058),(.29,.063)]]
a,w=np.array(sum(tables,[])).T
X=np.log(a/w)
moment=lambda s,p:np.sum((w*np.exp(s*X))**p)/2
gamma=brentq(lambda s:moment(s,1)-1,1,2)
B=w*np.exp(gamma*X)
assert max(moment(1,1),moment(0,1),sum(a**4)/2)<1
assert sum(B*np.log(B))<0 and moment(gamma,2)<1
print("synthetic gamma %.9f, second weight sum %.9f"%(gamma,moment(gamma,2)))
# Compare exact recursion and generator including killing on a finite tree.
nodes=[s for k in range(6) for s in product([0,1],repeat=k)]
idx={v:j for j,v in enumerate(nodes)}
Q=np.zeros((len(nodes),len(nodes))); rate={():1.}
edges={}
for v in nodes:
    j=idx[v]
    Q[j,j]-=rate[v]
    if v: Q[j,idx[v[:-1]]]=rate[v]
    if len(v)==5: continue
    for i in (0,1):
        u=v+(i,)
        a0,w0=tables[i][(j+i)%2]
        edges[u]=a0,w0
        rate[u]=rate[v]*w0/a0
        Q[j,idx[u]]=rate[v]*w0
        Q[j,j]-=rate[v]*w0
def calc(v,x):
    y=x; A=1.; sub=0
    if len(v)<5:
        for i in (0,1):
            u=v+(i,); a0,w0=edges[u]
            l,b,r=calc(u,x*a0/w0)
            y+=w0*(1-l); A+=a0*b; sub+=w0*r
    return 1/(1+y),A,sub+y*y/(1+y)
one=np.ones(len(nodes)); eye=np.eye(len(nodes))
for x in (1e-4,.02,1.,3.):
    l,A,r=calc((),x)
    assert abs(A-np.linalg.solve(-Q,one)[0])<1.e-11
    assert abs(l-np.linalg.solve(x*eye-Q,eye[0])[0])<1.e-11
    assert abs(r-(x*A-1+l))<1.e-11
print("63 states, 4 transforms, mean and positive expansion OK")
