from itertools import product
import numpy as np
from math import sqrt,pi
from scipy.integrate import quad
for d in (2,3):
    k=2*d-1
    score=1.02-1.38/sqrt(k)
    assert score>.22 and 2*(1.03+1.38+.01)<8
    box=set(product(range(-1,2),repeat=d))-{(0,)*d}
    deg=min(sum(sum(abs(u-v) for u,v in zip(x,y))==1 for y in box) for x in box)
    assert deg>=2
    print("dimension, min shell degree, center lower score",d,deg,round(score,6))

rng=np.random.default_rng(13107)
spins=np.array(list(product((-1,1),repeat=9)),dtype=float)
center=4
S=[0,1,2,5,8,7,6,3]
ring=np.sum(4.006*spins[:,S]*spins[:,S[1:]+S[:1]],axis=1)
fields=np.array([-1.025,.451,.454,.459])
star=spins[:,center]*(spins[:,[1,3,5,7]]@fields)
bad=spins[:,center]!=spins[:,1]
for signs in product((-1,1),repeat=8):
    score=ring+star+.001*(spins[:,S]@np.array(signs))
    exact=spins[score.argmax()]
    locked=spins[(score-100*(~bad)).argmax()]
    assert abs(score.max()-score[bad].max()-2*fields.sum())<1.e-10
    assert np.all(exact[S]*locked[S]==-exact[4]*locked[4])
print('All 256 weak shell fields: exact penalty',round(2*fields.sum(),6))

# Exhaustive completion constrained by the actual iterated positive-score locks.
edges=[(3*i+j,3*((i+1)%3)+j) for i in range(3) for j in range(3)]
edges+=[(3*i+j,3*i+(j+1)%3) for i in range(3) for j in range(3)]
prod=spins[:,[i for i,j in edges]]*spins[:,[j for i,j in edges]]
seam=np.ones(len(edges))
seam[6:9]=-1
def run(J):
    mat=np.zeros((9,9))
    for u,(i,j) in zip(J,edges):
        mat[i,j]=mat[j,i]=u
    mask=np.ones(len(spins),bool)
    obj=prod@J
    exact=obj.max()
    kept=0
    for _ in range(4):
        j=np.argmax(abs(mat),axis=1)
        peak=abs(mat[np.arange(9),j])
        scores=peak-np.sqrt(np.maximum(0,(mat*mat).sum(1)-peak**2))
        i=scores.argmax()
        if scores[i]<=0:break
        k=j[i]
        sign=np.sign(mat[i,k])
        mask &= spins[:,i]==sign*spins[:,k]
        mat[k]+=sign*mat[i]
        mat[:,k]=mat[k]
        mat[k,k]=0
        mat[i]=mat[:,i]=0
        kept+=1
    q=np.argmax(np.where(mask,obj,-np.inf))
    assert abs(obj[q]-np.sum(J*prod[q]))<1.e-10 and obj[q]<=exact+1.e-10
    return exact,obj[q],prod[q],prod[np.argmax(obj)]
changed=np.zeros(3,int)
for _ in range(1024):
    J=rng.normal(size=len(edges))
    a,b,x,y=run(J)
    c,d,u,v=run(seam*J)
    changed+=np.array([(a-b+c-d)>1.e-9,abs((a-c)-(b-d))>1.e-9,np.any((x!=u*seam)!=(y!=v*seam))])
assert min(changed)>0
print("1024 tori with early completion: changed sector, contrast, wall",*changed)

# Y=sign(x)*y, D=(0,sign(x)). The omitted derivative is a jump in x.
wall=quad(lambda r:2*np.arcsin(r)/pi,0,1)[0]
cross=quad(lambda r:2*np.arcsin(r)/pi,0,1)[0]
B2=1+wall-2*cross
assert abs(B2-2/pi)<1.e-9
assert abs(1-sqrt(wall))<=sqrt(B2)
print('test score: integrated wall norm and jump norm squared',round(wall,6),round(B2,6))
