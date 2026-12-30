"""Row/column replacement MC. W[i,j,a,b] is the log-amplitude bond weight."""
from model import *
from numba import njit
from math import log,exp
@njit(cache=True)
def seed(s):
    np.random.seed(s)
@njit(cache=True,inline='always')
def cross(W,s,i,a,j,b):
    return W[i,j,a,b]-W[i,j,a,s[j]]-W[i,j,s[i],b]+W[i,j,s[i],s[j]]
@njit(cache=True,inline='always')
def dj(W,s,field,i,j,sig):
    if i==j:return 0.
    a=s[i]-sig;b=s[j]+sig
    return field[i,a]-field[i,s[i]]+field[j,b]-field[j,s[j]]+cross(W,s,i,a,j,b)
@njit(cache=True)
def dj2(W,s,field,i,j,k,l):
    if i==j:return dj(W,s,field,k,l,2)
    if k==l:return dj(W,s,field,i,j,1)
    if i!=k and i!=l and j!=k and j!=l:
        return (dj(W,s,field,i,j,1)+dj(W,s,field,k,l,2)
            +cross(W,s,i,s[i]-1,k,s[k]-2)+cross(W,s,i,s[i]-1,l,s[l]+2)
            +cross(W,s,j,s[j]+1,k,s[k]-2)+cross(W,s,j,s[j]+1,l,s[l]+2))
    z=0.
    ix=(i,j,k,l); delta=(-1,1,-2,2)
    for t in range(4):
        p=ix[t];a=s[p]
        if (t>=2 and (p==i or p==j)):continue
        for u in range(4):
            if ix[u]==p:a+=delta[u]
        z+=field[p,a]-field[p,s[p]]
        for u in range(t):
            q=ix[u]
            if (u>=2 and (q==i or q==j)):continue
            b=s[q]
            for v in range(4):
                if ix[v]==q:b+=delta[v]
            z+=cross(W,s,p,a,q,b)
    return z

@njit(cache=True,inline='always')
def row(F,pos,inv,spin,a,j):
    r=0.
    if spin==0:
        for b in range(pos.shape[1]):r+=F[j,pos[1,b]]*inv[b,a]
    else:
        for b in range(pos.shape[1]):r+=inv[a,b]*F[pos[0,b],j]
    return r

@njit(cache=True)
def accept_det(F,pos,inv,spin,a,j,r,tmp):
    n=pos.shape[1]
    if spin==0:
        tmp[:]=0.
        for b in range(n):
            v=F[j,pos[1,b]]
            for c in range(n):tmp[c]+=v*inv[b,c]
        tmp[a]-=1.
        for b in range(n):
            v=inv[b,a]/r
            for c in range(n):inv[b,c]-=v*tmp[c]
    else:
        for b in range(n):tmp[b]=F[pos[0,b],j]
        for b in range(n):
            v=0.
            for c in range(n):v+=inv[b,c]*tmp[c]
            v-=(b==a)
            if b!=a:
                scale=v/r
                for c in range(n):inv[b,c]-=scale*inv[a,c]
        for c in range(n):inv[a,c]/=r
    pos[spin,a]=j

@njit(cache=True)
def accept_sites(W,s,field,i,j,sig):
    for p in range(len(s)):
        for b in range(4):
            field[p,b]+=W[i,p,s[i]-sig,b]-W[i,p,s[i],b]+W[j,p,s[j]+sig,b]-W[j,p,s[j],b]
    s[i]-=sig;s[j]+=sig

@njit(cache=True)
def rebuild(F,pos,inv):
    n=pos.shape[1]
    A=np.empty((n,n))
    for i in range(n):
        for j in range(n):
            A[i,j]=F[pos[0,i],pos[1,j]]
    inv[:]=np.linalg.inv(A)

@njit(cache=True)
def sweeps(F,W,nn,pos,inv,s,field,count):
    V=len(s); n=pos.shape[1]; tmp=np.empty(n)
    hit=0; moves=0; swaps=0
    # Each proposal kernel is symmetric on unordered spin sets.
    for step in range(count):
        for z in range(2*n+V//16):
            spin=np.random.randint(2); sig=spin+1
            a=np.random.randint(n)
            i=pos[spin,a]
            j=nn[i,np.random.randint(4)] if z<2*n else np.random.randint(V)
            if s[j]&sig:continue
            r=row(F,pos,inv,spin,a,j)
            if r!=0. and (log(np.random.random())<2*(log(abs(r))+dj(W,s,field,i,j,sig))):
                accept_det(F,pos,inv,spin,a,j,r,tmp)
                accept_sites(W,s,field,i,j,sig)
                hit+=1
        # Pick a uniformly random site pair, half the time on a bond.
        for z in range(V//4):
            i=np.random.randint(V)
            j=nn[i,np.random.randint(4)] if z<V//8 else np.random.randint(V)
            if (s[i]!=1 or s[j]!=2) and (s[i]!=2 or s[j]!=1):continue
            if s[i]==2:i,j=j,i
            a=-1;b=-1
            for m in range(n):
                if pos[0,m]==i:a=m
                if pos[1,m]==j:b=m
            # Border replacement. Construct the new up row times inverse.
            tmp[:]=0.
            for k in range(n):
                f=F[j,pos[1,k]]
                for m in range(n):tmp[m]+=f*inv[k,m]
            ru=tmp[a]
            e=F[j,i]
            for k in range(n):e-=tmp[k]*F[pos[0,k],i]
            rd=row(F,pos,inv,1,b,i)
            r=ru*rd+e*inv[b,a]
            moves+=1
            if r!=0 and log(np.random.random())<2*(log(abs(r))+dj2(W,s,field,i,j,j,i)):
                if abs(ru)>1.e-4:
                    accept_det(F,pos,inv,0,a,j,ru,tmp)
                    rd2=row(F,pos,inv,1,b,i)
                    if abs(rd2)>1.e-5 and abs(rd2*ru-r)<=1.e-9*abs(r):
                        accept_det(F,pos,inv,1,b,i,rd2,tmp)
                    else:
                        pos[1,b]=i;rebuild(F,pos,inv)
                else:
                    pos[0,a]=j;pos[1,b]=i;rebuild(F,pos,inv)
                accept_sites(W,s,field,i,j,1)
                accept_sites(W,s,field,j,i,2)
                swaps+=1
    return hit,moves,swaps

@njit(cache=True)
def energy(F,W,nn,U,pos,inv,s,field):
    total=0.
    for spin in range(2):
        sig=spin+1
        for a in range(pos.shape[1]):
            i=pos[spin,a]
            for j in nn[i]:
                if (s[j]&sig)==0:
                    total-=row(F,pos,inv,spin,a,j)*exp(dj(W,s,field,i,j,sig))
    D=0
    for i in range(len(s)):
        D+=s[i]==3
    return total+U*D,D

class Chain:
    def __init__(self,model,rng,pos=None):
        self.m=model
        V=model.L**2
        self.pos=np.array([rng.choice(V,size=model.n,replace=False) for _ in (0,1)],np.int64) if pos is None else np.array(pos,np.int64)
        self.nstep=0
        self.maxerr=0.
        self.reset(False)
    def reset(self,test=True):
        A=self.m.F[np.ix_(*self.pos)]
        s=occup(self.m.L**2,self.pos)
        field=self.m.fields(s)
        if test:
            if not np.array_equal(s,self.s) or np.max(abs(field-self.field))>1e-8:raise ValueError('fields')
            err=np.max(abs(A@self.inv-np.eye(self.m.n)))
            self.maxerr=max(self.maxerr,err)
            if err>1.e-5 or not np.isfinite(err):raise ValueError(('inverse',err))
        self.s=s;self.field=field;self.inv=np.ascontiguousarray(np.linalg.inv(A))
    def step(self,n):
        self.nstep+=n
        return sweeps(self.m.F,self.m.W,self.m.nn,self.pos,self.inv,self.s,self.field,n)
    def e(self):
        return energy(self.m.F,self.m.W,self.m.nn,self.m.U,self.pos,self.inv,self.s,self.field)

if __name__=='__main__':
    from time import perf_counter
    seed(201)
    for tag in MODES:
        model=load(tag,2)
        c=Chain(model,np.random.default_rng(201))
        print(tag,c.e(),c.step(1),c.e(),flush=True)
        c.reset()
        start=perf_counter()
        out=[]
        for i in range(1000):
            stat=c.step(1)
            out.append(c.e())
            if i%12==0:c.reset()
        a=np.array(out[200:])
        print(tag,'time',perf_counter()-start,'mean',a.mean(0)/256,'var',a.var(0)/256,'resid',c.maxerr,flush=True)
