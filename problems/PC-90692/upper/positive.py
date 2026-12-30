"""Lower Bernstein control nets for P on the complete cube."""
from pathlib import Path
import sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
from spectral import np,read,require,njit,permutations
from integrals import flatten
from math import comb,lcm
from collections import Counter
degree=30
def initial(P):
    n=degree
    h=lcm(*(comb(n,j)for j in range(n+1)))
    conv=np.empty((n+1,n+1),dtype=object)
    for l in range(n+1):
        for k in range(n+1):
            x=sum((-1)**(k-j)*comb(2*k,2*j)*comb(n-k,l-j)for j in range(min(l,k)+1))
            conv[l,k]=x*(h//comb(n,l))
    coeff,d=flatten(P)
    cube=np.zeros((n+1,)*3,dtype=object)
    for k,a in coeff.items():
        for p in permutations(k):cube[p]+=a
    for i in range(3):
        cube=(conv@cube.reshape(n+1,-1)).reshape(cube.shape).transpose(1,2,0)
    # Every entry is the exact Bernstein coefficient times this denominator.
    return cube,6*d*h**3
@njit
def midpoint(a):
    # Values are restricted to (-2^61,2^61), safe for pairwise additions.
    n=a.shape[0]-1
    b=np.empty_like(a)
    x=a.copy()
    for t in range(n+1):
        for j in range(a.shape[1]):b[n-t,j]=x[n,j]
        for k in range(n,t,-1):
            for j in range(a.shape[1]):x[k,j]=(x[k,j]+x[k-1,j])>>1
    return x,b
def halve(a,axis):
    x=np.ascontiguousarray(a.swapaxes(0,axis))
    out=midpoint(x.reshape(x.shape[0],-1))
    return [y.reshape(x.shape).swapaxes(0,axis)for y in out]
def exact_half(a,axis):
    x=a.swapaxes(0,axis).copy()
    b=np.empty_like(x)
    n=len(x)-1
    for t in range(n+1):
        b[n-t]=x[n]*(1<<(n-t))
        x[t+1:]=x[t:-1]+x[t+1:]
    for j in range(n):x[j]*=1<<(n-j)
    return x.swapaxes(0,axis),b.swapaxes(0,axis)
def children(c,u,split):
    i,j,k=u
    for a,x in enumerate(split(c,0),i*2):
        for b,y in enumerate(split(x,1),j*2):
            if a>b:continue
            for h,z in enumerate(split(y,2),k*2):
                if b<=h:yield (a,b,h),z
def certify(P):
    t=time.perf_counter()
    C,d=initial(P)
    hist=Counter()
    stats=Counter()
    lower=[]
    def scan(c,z,u,depth):
        if z:
            m=max(abs(c.min()),abs(c.max()))
            bits=min(48,60+z.bit_length()-max(m,1).bit_length())
            if bits<34:
                require(depth<=3)
                for v,x in children(c,u,exact_half):scan(x,z<<(3*degree),v,depth+1)
                return
            val=((c<<bits)//z).astype(np.int64)
            require(val.min()>-(1<<61)and val.max()<1<<61)
            stats[bits]+=1
        else:
            val=c
            bits=0
        def audit(a,k,j):
            m=int(a.min())
            if m>=0:
                hist[j]+=1
                lower.append(m<<(48-bits))
                return
            if j>=20:raise ArithmeticError(('subdivision limit',k,j,m,bits))
            for v,x in children(a,k,halve):audit(x,v,j+1)
        audit(val,u,depth)
    scan(C,d,(0,0,0),0)
    print('accepted depths',dict(hist),'initial scales',dict(stats),'minimum lower x 2^48',min(lower),'seconds',round(time.perf_counter()-t,2),flush=True)
    require(lower and sum(hist.values())==len(lower)and min(lower)>=0)
if __name__=='__main__':certify(read()[0])
