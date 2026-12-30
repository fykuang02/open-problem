"""Physical Fock-space check using explicit amplitudes at 4x4, N_up=N_down=2."""
from h9 import Lattice,np,orth,tr,proj
from observe import measure
from itertools import combinations

def matrices(V,m):
    remove=list(combinations(range(V),m-1))
    rn={key:i for i,key in enumerate(remove)}
    full=list(combinations(range(V),m))
    c=np.zeros((V,len(remove),len(full)))
    for col,state in enumerate(full):
        for k,label in enumerate(state):
            row=rn[state[:k]+state[k+1:]]
            c[label,row,col]=(-1.)**k
    return c,np.array(full)

def gram(states):
    arr=np.array(states).reshape(len(states),-1)
    return arr@arr.T

def amplitudes(l,q,a):
    V,n=l.v,l.n
    holes=np.array([np.setdiff1d(np.arange(V),inds) for inds in a])
    f=np.concatenate([l.basis@q[:,:n],l.basis@q[:,n:]],axis=1)
    f=f.transpose(1,0,2).reshape(2*V,V)
    # Apply occupied hole creators (= down annihilators) to a full down-spin reference.
    psi=np.empty((len(a),len(a)))
    for i,state in enumerate(a):
        rows=np.hstack([np.tile(state,(len(a),1)),V+holes])
        psi[i]=np.linalg.det(f[rows])*(-1.)**holes.sum(axis=1)
    prob=np.sum(psi*psi)
    psi/=np.sqrt(prob)
    return psi,prob

def trial(l,q,flip=False):
    V,m,n=l.v,l.m,l.n
    c,a=matrices(V,m)
    create,_=matrices(V,m+1)
    create=tr(create)
    psi,prob=amplitudes(l,q,a)
    if flip:
        from phase import split,coefficients
        v,p,gap=split(l,q)
        phi,_=amplitudes(l,v,a)
        overlap=np.vdot(phi,psi)
        if abs(overlap**2-p)>2e-10:raise ArithmeticError("overlap")
        psi=psi-2*overlap*phi
    T=np.zeros_like(l.Tfull)
    D=np.zeros_like(l.Dfull)
    for i in range(V):
        x,y=i%l.L,i//l.L
        for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
            j=(x+dx)%l.L+l.L*((y+dy)%l.L)
            T[i,j]=-1.
            D[i,j]=1. if dx else -1.
    hop=np.einsum('ij,ika,jkb->ab',T,c,c,optimize=True)
    onsite=(a[:,None,:,None]==a[None,:,None,:]).sum(axis=(2,3))
    action=hop@psi+psi@hop.T+l.U*onsite*psi
    energy=np.sum(psi*action)
    residual=np.sum((action-energy*psi)**2)
    Ga=gram(c@psi)
    Gb=gram(psi@tr(c))
    occ=(np.arange(V)[:,None,None]==a[None,:,:]).sum(axis=2)
    z=(occ[:,:,None]-occ[:,None,:])/2
    density=occ[:,:,None]+occ[:,None,:]-2*m/V
    cc=gram(density*psi)
    zz=gram(z*psi)
    ss=zz+(gram(c@psi@tr(create))+gram(create@psi@tr(c)))/2
    pairs=[]; normal=np.zeros((V,V))
    # Spin-sector permutation signs are common phases within each Gram matrix.
    for i in range(V):
        vec=0.
        for di in np.flatnonzero(D[i]):
            vec+=D[i,di]*(c[i]@psi@c[di].T+c[di]@psi@c[i].T)
            for j in range(V):
                for dj in np.flatnonzero(D[j]):
                    normal[i,j]+=D[i,di]*D[j,dj]*(
                        Ga[i,j]*Gb[di,dj]+Ga[di,j]*Gb[i,dj]+
                        Ga[i,dj]*Gb[di,j]+Ga[di,dj]*Gb[i,j])/32
        pairs.append(vec/(4*np.sqrt(2)))
    pair=gram(pairs)
    stats,arr=measure(l,q)
    expected={"prob":prob,"e":energy/V,"variance":residual/V,"P":pair.mean(),
              "Q":(pair-normal)[l.mask].mean(),"d":np.sum(onsite*psi**2)/V}
    if flip:
        slope,_=coefficients(l,q)
        est={k:stats[k]+2*slope.get(k,0) for k in expected}
        est["variance"]+=2*slope["second"]-V*(est["e"]**2-stats["e"]**2)
        err={k:abs(v-est[k]) for k,v in expected.items()}
        err["normal"]=np.max(abs(normal[:n]-arr["normal"]))
        err["Ga"]=np.max(abs(l.unfold(arr["Ga"])-Ga))
        err["Gb"]=np.max(abs(l.unfold(arr["Gb"])-Gb))
        err["S_str"]=abs(np.sum(ss*np.cos(2*np.pi*((l.L//2-1)*(l.x[:,None]-l.x)/l.L+(l.y[:,None]-l.y)/2)))/V-stats["S_str"]-2*slope["S_str"])
        err["N_ch"]=abs(np.sum(cc*np.cos(4*np.pi*(l.x[:,None]-l.x)/l.L))/V-stats["N_ch"]-2*slope["N_ch"])
        if max(err.values())>2e-10:raise ValueError(err)
        print("phase pi","p",p,"max abs difference",max(err.values()))
        return
    err={k:abs(v-stats[k]) for k,v in expected.items()}
    for k,value in dict(pair=pair,normal=normal,cc=cc,zz=zz,ss=ss).items():
        err[k]=np.max(abs(value[:n]-arr[k]))
    err["Ga"]=np.max(abs(l.unfold(arr["Ga"])-Ga))
    err["Gb"]=np.max(abs(l.unfold(arr["Gb"])-Gb))
    e,g,_=l.gradient(q)
    err["same energy"]=abs(e-energy)/V
    if max(err.values())>=2e-10:raise ValueError(err)
    print("basis",psi.size,"prob",prob,"energy",energy/V,"variance",residual/V,
          "Q",expected["Q"],"max abs difference",max(err.values()))
    rng=np.random.default_rng(451)
    a=proj(q,rng.normal(size=q.shape)); a/=np.linalg.norm(a)
    h=0.002
    def cen(d):
        return (l.gradient(orth(q+d*a))[0]-l.gradient(orth(q-d*a))[0])/(2*d)
    numeric=(4*cen(h/2)-cen(h))/3
    gap=abs(2*np.vdot(g,a)-numeric)
    print("derivative gap",gap)
    if gap>5e-8:raise ValueError(gap)

if __name__=="__main__":
    l=Lattice(4,2)
    rng=np.random.default_rng(526)
    w=orth(rng.normal(size=(l.b,2*l.n,l.n)))
    # Last k=pi/2 block has separate even and odd rows in the 4-square.
    # Arbitrary mixing here would violate the decoupled reflection sectors.
    for p in (0,1):
        rows=np.arange(2*l.n).reshape(4,l.L)[p::2].ravel()
        w[-1,rows,:]=0
        w[-1,rows,p*l.L:(p+1)*l.L]=orth(rng.normal(size=(2*l.L,l.L)))
    trial(l,w)
    trial(l,w,True)
    trial(l,l.start(1.25,-.2,.35)[0])
