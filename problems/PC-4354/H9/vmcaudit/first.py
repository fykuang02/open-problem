"""Sensitivity of the first (discarded) sweep to the incremental updates."""
from starts import *
import numba as nb
from math import log
jit=nb.njit
def nocache(*args,**kw):
    kw['cache']=False
    return jit(*args,**kw)
nb.njit=nocache
try:
    import kernel
finally:
    nb.njit=jit
X,Y=divmod(np.arange(V),16)
d2=((X[:,None]-X+8)%16-8)**2+((Y[:,None]-Y+8)%16-8)**2
near=np.column_stack(((X+1)%16*16+Y,(X-1)%16*16+Y,X*16+(Y+1)%16,X*16+(Y-1)%16))
def prepare(tag):
    _,f,(g,dh),q,s=model(tag)
    F=np.array(f).reshape(V,V)
    Wq=np.zeros_like(F);Ws=np.zeros_like(F)
    for d,x in q.items(): Wq[d2==d]=x
    for d,x in s.items(): Ws[d2==d]=x
    def psi(u,d):
        a=np.zeros(V);b=np.zeros(V);a[u]=1;b[d]=1
        z=a-b;x=a+b-.875
        doub=a*b;hole=(1-a)*(1-b)
        return np.linalg.slogdet(F[np.ix_(u,d)])[1]-g*doub.sum()-dh*(hole[near].sum(1)@doub)-0.5*(x@Wq@x+z@Ws@z)
    return psi
def direct(start,code,psi):
    rng=np.random.RandomState(code)
    pos=start.copy()
    score=psi(*pos)
    loggap=np.inf
    cnt=[0,0,0]
    def trial(p):
        nonlocal loggap,score,pos
        new=psi(*p)
        if np.isneginf(new):return False
        gap=2*(new-score)-log(rng.random_sample())
        loggap=min(loggap,abs(gap))
        if gap>0:
            pos=p
            score=new
            return True
        return False
    for z in range(240):
        sig=rng.randint(2);j=rng.randint(112)
        i=pos[sig,j]
        k=near[i,rng.randint(4)] if z<224 else rng.randint(256)
        if k in pos[sig]:continue
        p=pos.copy();p[sig,j]=k
        if trial(p):cnt[0]+=1
    for z in range(64):
        i=rng.randint(256)
        j=near[i,rng.randint(4)] if z<32 else rng.randint(256)
        if i in pos[1]:i,j=j,i
        if i in pos[0] and i not in pos[1] and j not in pos[0] and j in pos[1]:
            cnt[1]+=1
            p=pos.copy()
            p[0,pos[0]==i]=j;p[1,pos[1]==j]=i
            if trial(p):cnt[2]+=1
    return pos,tuple(cnt),loggap
if __name__=='__main__':
    for tag in SHA:
        level=int(tag[1]); b=tag[3:];j=['Stripe','dBCS','Coex'].index(b)
        m=load(b,level)
        psi=prepare(tag)
        worst=before=0.;mingap=np.inf
        for i in range(32):
            rng=np.random.default_rng(np.random.SeedSequence([30312030,100*level+j,i]))
            code=int(rng.integers(2**31))
            kernel.seed(code)
            c=kernel.Chain(m,rng)
            p=c.pos.copy()
            before=max(before,abs(m.F[np.ix_(*p)]@c.inv-np.eye(K)).max())
            stats=c.step(1)
            worst=max(worst,abs(m.F[np.ix_(*c.pos)]@c.inv-np.eye(K)).max())
            q,ct,gap=direct(p,code,psi)
            require(np.array_equal(q,c.pos) and ct==stats,(tag,i,ct,stats,np.sum(q!=c.pos)))
            mingap=min(gap,mingap)
        print(tag,'32 matches. Max residual before %.4g after %.4g, smallest log gap %.4g'%(before,worst,mingap),flush=True)
