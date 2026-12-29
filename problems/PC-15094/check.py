import numpy as np
from itertools import product
G=list(product(range(4),repeat=2))
E=[(0,1),(1,2),(2,0)]
def count(F):
    if len(F)>=2:return 1
    return 3-len(F)
def idx(x,y):return x*16+((y-x)%4)*4+(-y)%4
z=np.zeros(3)
for T in product(range(3),repeat=3):
    rho=np.zeros((64,64))
    for a,b in G:
        for c,d in G:
            h=[0,a-c,b-d]
            if all((h[i]-h[j])%(2**t)==0 for t,(i,j) in zip(T,E)):
                rho[idx(a,b),idx(c,d)]=1/16
    pt=rho.reshape(4,16,4,16).transpose(2,1,0,3).reshape(64,64)
    obs=abs(np.linalg.eigvalsh(pt)).sum()
    R=[]
    for j in (1,2):
        D={i for i,t in enumerate(T) if t>=j}
        R.append(2**(count(D)-count(D|{0})-count(D|{1,2})+1))
    assert abs(obs-R[0]*R[1])<1e-11
    z+=np.array([obs]+R)/27
assert abs(z[0]-z[1]*z[2])>.001
print('27 nested flag configurations, all partial transposes agree')
print('joint mean %.8f, product of separate means %.8f'%(z[0],z[1]*z[2]))
