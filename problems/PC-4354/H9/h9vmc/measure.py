"""Origin-resolved one-body matrix, nearest-neighbor singlet matrix, spin and charge."""
from kernel import *
from functools import lru_cache

@lru_cache(None)
def bonds(L):
    V=L*L
    nn=lattice(L)[2]
    start=np.repeat(np.arange(V),2)
    end=nn[:,[0,2]].ravel()
    return start,end

@lru_cache(None)
def geometry(L):
    V=L*L
    x,y,nn,d2=lattice(L)
    start,end=bonds(L)
    # Local singlet basis p_{x,d}, d=x+,y+. Delta=D p, with D=indices and signs / 4.
    dmap=np.column_stack((2*np.arange(V),2*nn[:,1],2*np.arange(V)+1,2*nn[:,3]+1))
    sg=np.array([1,1,-1,-1])
    far=(8*d2>=V)
    disp=(x[None,:]-x[:,None])%L*L+(y[None,:]-y[:,None])%L
    return dmap,sg,far,disp
def pair_map(P,L):
    ids,sg,far,d=geometry(L)
    V=L*L
    mid=(P[:,ids]*sg).sum(axis=2)
    return (mid[ids,:]*sg[None,:,None]).sum(axis=1)/16
def wick(g,L):
    a,b=bonds(L)
    return sum(g[0][i[:,None],j[None,:]]*g[1][k[:,None],l[None,:]]
        for i,k in [(a,b),(b,a)] for j,l in [(a,b),(b,a)])/2
def avg_g(g,L):
    disp=geometry(L)[3]
    return np.array([np.bincount(disp.ravel(),weights=u.ravel())[disp]/(L*L) for u in g])

def replacements(m,pos,inv):
    X=m.F[:,pos[1]]
    Y=m.F[pos[0],:]
    ru=X@inv
    rd=inv@Y
    defect=m.F-ru@Y
    # Where the replacement is the original occupied site, use exact identities.
    ru[pos[0]]=np.eye(m.n)
    rd[:,pos[1]]=np.eye(m.n)
    defect[pos[0],:]=0.
    defect[:,pos[1]]=0.
    return ru,rd,defect

@njit(cache=True)
def observe(W,s,field,pos,inv,ru,rd,defect,start,end):
    V=len(s);n=pos.shape[1]
    order=np.full((2,V),-1,np.int64)
    g=np.zeros((2,V,V))
    trans=np.zeros((V,V))
    pp=np.zeros((2*V,2*V))
    for spin in range(2):
        for a in range(n):
            i=pos[spin,a]
            order[spin,i]=a
            g[spin,i,i]=1.
            for j in range(V):
                if s[j]&(spin+1):continue
                d=ru[j,a] if spin==0 else rd[a,j]
                g[spin,i,j]=d*exp(dj(W,s,field,i,j,spin+1))
    for a in range(n):
        i=pos[0,a]
        if s[i]==1:
            trans[i,i]=1.
            for b in range(n):
                k=pos[1,b]
                if s[k]==2:
                    trans[i,k]=-(ru[k,a]*rd[b,i]+inv[b,a]*defect[k,i])*exp(dj2(W,s,field,i,k,k,i))
    for alpha in range(2*V):
        for flip in range(2):
            i=start[alpha] if flip==0 else end[alpha]
            k=end[alpha] if flip==0 else start[alpha]
            a=order[0,i];b=order[1,k]
            if a<0 or b<0:continue
            invba=inv[b,a]
            for beta in range(2*V):
                for fl in range(2):
                    j=start[beta] if fl==0 else end[beta]
                    l=end[beta] if fl==0 else start[beta]
                    if (j!=i and s[j]&1) or (l!=k and s[l]&2):continue
                    r=ru[j,a]*rd[b,l]+invba*defect[j,l]
                    pp[alpha,beta]+=0.5*r*exp(dj2(W,s,field,i,j,k,l))
    return g,trans,pp
def measure(c):
    m=c.m
    return observe(m.W,c.s,c.field,c.pos,c.inv,*replacements(m,c.pos,c.inv),*bonds(m.L))
def structure(trans,L):
    disp=geometry(L)[3]
    return np.fft.fft2(np.bincount(disp.ravel(),weights=trans.ravel()).reshape(L,L)).real/L**2
def power(v,L):
    return np.abs(np.fft.fft2(v.reshape(-1,L,L),axes=(-1,-2)))**2/L**2
if __name__=='__main__':
    from time import perf_counter
    seed(161)
    m=load('Coex',2)
    c=Chain(m,np.random.default_rng(31))
    for _ in range(12):
        c.step(10);c.reset()
    g,tr,p=measure(c)
    gs=np.zeros_like(g);ts=np.zeros_like(tr);ps=np.zeros_like(p)
    t0=perf_counter()
    for _ in range(200):
        c.step(4);c.reset()
        g,tr,p=measure(c)
        gs+=g;ts+=tr;ps+=p
    G=gs/200
    P=pair_map(ps/200,m.L)
    print('200 observations with 4 sweeps',perf_counter()-t0)
    print('raw uniform',P.mean(),'far',P[geometry(m.L)[2]].mean(),'peak transverse',structure(ts/200,m.L).max(),'mean kinetic',-(G[:,np.arange(256)[:,None],m.nn]).sum()/256)
