"""Recompute every legal proposed determinant in the first 13 warmup sweeps."""
from kernel import *
@njit(cache=True)
def magnitude(F,pos):
    n=pos.shape[1]
    A=np.empty((n,n))
    for i in range(n):
        for j in range(n):A[i,j]=F[pos[0,i],pos[1,j]]
    return np.linalg.slogdet(A)[1]
@njit(cache=True)
def warm(F,W,nn,pos,s,field,count):
    v=len(s);n=pos.shape[1]
    old=magnitude(F,pos)
    if not np.isfinite(old):raise ArithmeticError('initial matrix')
    for it in range(count):
        for z in range(2*n+v//16):
            spin=np.random.randint(2);sig=spin+1
            a=np.random.randint(n)
            i=pos[spin,a]
            j=nn[i,np.random.randint(4)] if z<2*n else np.random.randint(v)
            if s[j]&sig:continue
            pos[spin,a]=j
            new=magnitude(F,pos)
            if new!=-np.inf and log(np.random.random())<2*(new-old+dj(W,s,field,i,j,sig)):
                old=new;accept_sites(W,s,field,i,j,sig)
            else:pos[spin,a]=i
        for z in range(v//4):
            i=np.random.randint(v)
            j=nn[i,np.random.randint(4)] if z<v//8 else np.random.randint(v)
            if s[i]==2 and s[j]==1:i,j=j,i
            if s[i]!=1 or s[j]!=2:continue
            a=-1;b=-1
            for p in range(n):
                if pos[0,p]==i:a=p
                if pos[1,p]==j:b=p
            pos[0,a]=j;pos[1,b]=i
            new=magnitude(F,pos)
            if new!=-np.inf and log(np.random.random())<2*(new-old+dj2(W,s,field,i,j,j,i)):
                old=new
                accept_sites(W,s,field,i,j,1);accept_sites(W,s,field,j,i,2)
            else:pos[0,a]=i;pos[1,b]=j
    if not np.isfinite(old):raise ArithmeticError('warm matrix')
def dense(chain,count=13):
    m=chain.m
    warm(m.F,m.W,m.nn,chain.pos,chain.s,chain.field,count)
    if not np.array_equal(chain.s,occup(m.L**2,chain.pos)):raise ArithmeticError('warm state')
    chain.nstep+=count
    chain.reset(False)
