"""Check sampled microscopic correlations on a fixed auxiliary reversible grid."""
from itertools import combinations_with_replacement,product
from math import exp,sqrt
import numpy as np

# Six ordered positional states. Each of three free gaps takes an integer
# from 0 through 2 and their sum is 2. The discrete gate fraction is 1/2.
ys=list(combinations_with_replacement(range(3),2))
g=[sum((a,b-a)[i]>=1 for a,b in ys)/len(ys) for i in range(2)]
assert g==[.5,.5]
V=[y+x for y in ys for x in product(range(6),repeat=2)]
index={v:i for i,v in enumerate(V)}
z=.25
eps=.03
alpha=eps+(1-eps)*g[0]
p=z/(1+z)
def weight(v,h):
    a,b,x,y=v
    m=1.
    for i,(s,left,gap) in enumerate(((x,5,a),(y,x,b-a))):
        if s>=4:m*=z
        elif s>=2:m*=h*(1 if (left>=4 and gap>=1) else eps)
    return m
def observable(v):
    a,b,x,y=v
    if x in (2,3) or y in (2,3):return 0.
    return ((y>=4)-p)/sqrt(p*(1-p))
def corr(A,f):
    s,V=np.linalg.eigh(A)
    assert s[0]>-1e-7
    return np.sum((V.T@f)**2*np.exp(-s))
# Scaled t=1/(h*alpha), symmetric representation of the two-state killing matrix.
def reduced(z,eps):
    p=z/(1+z)
    c=eps+(1-eps)*g[0]
    S=np.array([[1+(1+1/z)*eps/c,-1/sqrt(z)],[-1/sqrt(z),1+2/z]])
    return corr(S,np.sqrt([1-p,p]))
goal=reduced(z,eps)
print('chain site-2 correlation',round(goal,7))
for h in (.02,.005,.001,.0002):
    w=np.array([weight(v,h) for v in V])
    A=np.zeros((len(V),len(V)))
    for i,v in enumerate(V):
        for k in range(4):
            u=list(v)
            u[k]+=1
            j=index.get(tuple(u))
            if j is None:continue
            conductance=(1 if k<2 else 4)*2/(1/w[i]+1/w[j])
            A[i,i]+=conductance/w[i];A[j,j]+=conductance/w[j]
            A[i,j]=A[j,i]=-conductance/sqrt(w[i]*w[j])
    f=np.array(list(map(observable,V)))*np.sqrt(w)
    measured=corr(A/(h*alpha),f/np.linalg.norm(f))
    print('h',h,'grid',round(measured,7),'difference',round(measured-goal,7))
assert abs(measured-goal)<.003
for z in (.1,.01,.001,.0001):
    measured=reduced(z,z*z)
    print('z',z,'soft process',round(measured,7))
assert abs(measured-exp(-.5))<.001
