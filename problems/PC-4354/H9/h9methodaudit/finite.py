"""Independent two-hop Fock calculation. Integer amplitudes, dyadic Jastrow factors."""
import os, sys
from pathlib import Path
for q in ('OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[q]='1'
os.environ['NUMBA_DISABLE_JIT']='1'
sys.path.insert(0,os.environ.get('H9_SAMPLER',str(Path(__file__).resolve().parents[1]/'h9vmc')))
from squared import local,Chain,Model
import random, math, numpy as np
from functools import lru_cache

def check(t,msg):
    if not t:raise ArithmeticError(msg)
def minor(F,u,d):
    # Fraction-free elimination on Python integers.
    A=[[F[i][j] for j in d] for i in u]
    n=len(A)
    prev=s=1
    for i in range(n-1):
        k=next((j for j in range(i,n) if A[j][i]),None)
        if k is None:return 0
        if k!=i:A[i],A[k]=A[k],A[i];s=-s
        pv=A[i][i]
        for j in range(i+1,n):
            for l in range(i+1,n):
                r,b=divmod(pv*A[j][l]-A[j][i]*A[i][l],prev)
                check(b==0,'pivot')
                A[j][l]=r
        prev=pv
    return s*A[-1][-1]

def audit(L,n,trials):
    R=random.Random(128883+L*10+n)
    V=L*L
    F=[[R.randrange(-3,4) for _ in range(V)] for _ in range(V)]
    F[-1]=F[0][:]
    for row in F:row[-2]=row[1]
    nbr=[[((x+i)%L)*L+(y+j)%L for i,j in [(-1,0),(1,0),(0,-1),(0,1)]]
            for x in range(L) for y in range(L)]
    unary=[(i,R.randrange(4)) for i in R.sample(range(V),4)]
    bonds=[(i,j,R.randrange(4),R.randrange(4)) for i,j in (R.sample(range(V),2) for _ in range(5))]
    h=np.zeros((V,4));W=np.zeros((V,V,4,4))
    for i,a in unary:h[i,a]+=math.log(2)
    for i,j,a,b in bonds:
        W[i,j,a,b]+=math.log(2);W[j,i,b,a]+=math.log(2)
    m=Model(L,n,np.array(F,float),h,W,np.array(nbr,np.int64),8.)
    @lru_cache(maxsize=40000)
    def weight(y):
        u,d=y
        sg=minor(F,u,d)
        if not sg:return 0
        t=[int(i in u)+2*int(i in d) for i in range(V)]
        return sg << (sum(t[i]==a for i,a in unary)+sum((t[i],t[j])==(a,b) for i,j,a,b in bonds))
    def act(y):
        # The diagonal and all hopping matrix elements of 4H+11.
        u,d=y
        yield 32*len(set(u)&set(d))+11,y
        for spin,a in enumerate(y):
            for i in a:
                for j in nbr[i]:
                    if j in a:continue
                    between=sum(min(i,j)<k<max(i,j) for k in a)
                    b=tuple(sorted(set(a)-{i}|{j}))
                    yield -4*(-1)**between, ((b,d) if not spin else (u,b))
    @lru_cache(maxsize=5000)
    def one(y):
        return sum(v*weight(z) for v,z in act(y))
    misses=0;back=0;different=0;count=0;worst=[0.,0.]
    while count<trials:
        slots=[R.sample(range(V),n) for _ in (0,1)]
        x=tuple(tuple(sorted(q)) for q in slots)
        a=weight(x)
        if not a:continue
        b=one(x)
        c=0
        for v,y in act(x):
            c+=v*one(y)
            if weight(y)==0:misses+=1;back+=int(bool(one(y)))
        # A random permutation in each spin block changes the slot convention.
        p,q=local(Chain(m,None,np.array(slots,np.int64)),-2.75)
        for k,(z,target) in enumerate(((4*p,b),(16*q,c))):
            er=abs(a*z-target)/max(abs(a),abs(target))
            check(er<1.e-8,(L,n,x,a,z,target))
            worst[k]=max(worst[k],er)
        different+=int(a*c!=b*b)
        count+=1
    check(misses>0 and back>0 and different>0,'insufficient coverage')
    print('L',L,'each spin',n,'origins',count,'one-hop nodes',misses,
          'with nonzero Hpsi',back,'max normalized errors',*['%.3g'%u for u in worst],flush=True)

if __name__=='__main__':
    for L,n,trials in [(3,3,24),(3,6,24),(3,8,12),(4,4,18),(4,10,8)]:
        audit(L,n,trials)
