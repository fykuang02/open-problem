"""A small 3D Edwards-Anderson Aizenman-Wehr diagnostic. Python, NumPy, Numba.
No claim of an extrapolation to a thermodynamic power law.
"""
from pathlib import Path
import numpy as np
import numba as nb
import sys
nb.set_num_threads(min(nb.get_num_threads(),6))
beta=np.array([.20,.30,.40,.48,.56,.64,.72,.80,.87,.94,1.,1.08,1.16,1.25])
slots=np.array([10,13])
def grid(L,W):
    assert L%2==W%2==0 and L>=W
    ids=np.arange(L**3).reshape((L,)*3)
    nbr=np.array([np.roll(ids,i,axis=ax).ravel() for i in [-1,1] for ax in range(3)]).T.copy()
    ix=np.indices((L,)*3).sum(0).ravel()
    order=np.argsort(ix%2)
    o=(L-W)//2
    core=ids[o:o+W,o:o+W,o:o+W]
    flag=np.isin(ids.ravel(),core.ravel())
    mask=flag[:,None]&flag[nbr[:,:3]]
    pairs=[]
    for r in range(1,W):
        for axis in range(3):
            c=core.swapaxes(axis,0)
            pairs += [(i,j,r) for i,j in zip(c[:-r].ravel(),c[r:].ravel())]
    return order,nbr,mask,np.array(pairs,dtype=np.int64)
def sample(L,W,seed):
    order,nbr,mask,pairs=grid(L,W)
    rng=np.random.default_rng(seed)
    fixed=rng.choice([-1,1],size=mask.shape)
    f=np.where(mask[None,:,:],fixed[None,:,:],rng.choice([-1,1],size=(4,)+mask.shape))
    J=np.empty((4,L**3,6),dtype=np.int8)
    J[:,:,:3]=f
    for ax in range(3):J[:,:,3+ax]=f[:,nbr[:,3+ax],ax]
    return J

@nb.njit
def energy(s,j,nbh):
    val=0
    for i in range(len(s)):
        for d in range(3):val-=s[i]*j[i,d]*s[nbh[i,d]]
    return val

@nb.njit
def pt(J,order,nbr,pairs,seed,temps,measure,warm,steps):
    np.random.seed(seed)
    k=len(temps);n=len(order)
    prob=np.empty((k,13))
    for g in range(k):
        for h in range(-6,7):prob[g,h+6]=1/(1+np.exp(-2*temps[g]*h))
    S=np.ones((k,n),dtype=np.int8)
    if seed%2:
        for u in range(k):
            for i in range(n):S[u,i]=1 if np.random.random()<.5 else -1
    E=np.array([energy(S[u],J,nbr) for u in range(k)],dtype=np.int64)
    loc=np.arange(k)
    sums=np.zeros((2,2,len(pairs)))
    swaps=np.zeros(k-1)
    for it in range(warm+steps):
        for g in range(k):
            u=loc[g]
            for i in order:
                field=0
                for q in range(6):field+=S[u,nbr[i,q]]*J[i,q]
                val=1 if np.random.random()<prob[g,field+6] else -1
                E[u]+=(S[u,i]-val)*field
                S[u,i]=val
        for g in range(it%2,k-1,2):
            u=loc[g];v=loc[g+1]
            if np.log(np.random.random()) < (temps[g]-temps[g+1])*(E[u]-E[v]):
                loc[g]=v;loc[g+1]=u;swaps[g]+=1
        if it>=warm and (it-warm)%8==0:
            part=(it-warm)//(steps//2)
            for a in range(2):
                s=S[loc[measure[a]]]
                for l in range(len(pairs)):
                    sums[part,a,l]+=s[pairs[l,0]]*s[pairs[l,1]]
    for u in range(k):assert E[u]==energy(S[u],J,nbr)
    return sums/(steps//16),swaps*2/(warm+steps)

@nb.njit(parallel=True)
def ensemble(J,order,nbr,pairs,seed,temps,measure,warm,steps):
    m=len(J);results=np.zeros((m,2,2,len(pairs)))
    swap=np.zeros((m,len(temps)-1))
    for i in nb.prange(m):
        results[i],swap[i]=pt(J[i],order,nbr,pairs,seed+i,temps,measure,warm,steps)
    return results,swap

def exact_test():
    order,nbr,_,pairs=grid(2,2)
    J=sample(2,2,250)[0]
    spins=1-2*((np.arange(256)[:,None]>>np.arange(8))&1)
    e=np.array([energy(s,J,nbr) for s in spins])
    w=np.exp(-beta[slots,None]*e)
    pred=(w/w.sum(1)[:,None])@(spins[:,pairs[:,0]]*spins[:,pairs[:,1]])
    runs,sw=ensemble(np.repeat(J[None,:,:],20,axis=0),order,nbr,pairs,55000,beta,slots,256,4096)
    error=abs(runs.mean((0,1))-pred).max()
    print("L=2 periodic multigraph vs exact, max correlation error",round(error,7),flush=True)
    assert error<.04
def generate(L,N=48):
    W=4
    order,nbr,mask,pairs=grid(L,W)
    assert mask.sum()==3*(W-1)*W**2
    allrows=[];allsw=[]
    for i in range(0,N,6):
        J=np.stack([sample(L,W,720000+1000*L+s) for s in range(i,i+6)])
        runs,sw=ensemble(np.repeat(J.reshape(-1,L**3,6),2,axis=0),order,nbr,pairs,900000+1000*L+i*8,beta,slots,2048,4096)
        allrows.append(runs.reshape(6,4,2,2,2,-1))
        allsw.append(sw)
        print("L",L,"inner samples",i+6,"swap min %.4f"%sw.min(),flush=True)
    np.savez_compressed(Path(__file__).with_name(f'ea{L}.npz'),corr=np.concatenate(allrows),pairs=pairs,swap=np.concatenate(allsw),beta=beta)
if __name__=='__main__':
    exact_test()
    for L in (6,8):generate(L)
