"""All momenta and all sites. Use translation by two rows only when accumulating site sums."""
from h9 import Lattice, diag, tr, np

def slab_coeff(l):
    # Transform matrices in the standing-wave basis to two origin rows times all destinations.
    mat=l.basis.reshape(l.b,l.b,l.n,l.n).diagonal(axis1=-2,axis2=-1)[:,:,::l.L]
    return np.einsum('ki,ktj->ijtk',mat[:,0,:],mat)

def slab(l,t,r):
    # r[k,i,x,j,y] where i,j are row parities. t[i,j,z,k] contains two basis functions.
    L,b=l.L,l.b
    v=r.reshape(b,2,L,2,L).transpose(1,3,0,2,4).reshape(2,2,b,L*L)
    return (t@v).reshape(2,2,b,L,L).transpose(0,3,2,1,4).reshape(l.n,l.v)

def measure(l,w,order=None,reference=None):
    n,V,b,L,U=l.n,l.v,l.b,l.L,l.U
    if reference is None:
        q,rot,z,invd,wt,norm=l.canonical(w,order)
    else:
        # A fixed-number bra projects any number-conserving quantity.
        q=reference
        transition=w@np.linalg.inv(tr(q)@w)@tr(q)
        z,wt,norm=[1.],[1.],1.
    t=slab_coeff(l)
    ident=np.eye(n,V)
    fill=2*l.m/V
    def s(r):
        return slab(l,t,r)
    def av(r):
        return np.diagonal(r,axis1=-2,axis2=-1).mean(axis=0)
    def tile(v):
        return np.tile(v,b)
    def both(r):
        return np.sum(r[:,:n,:n]*l.T,axis=(1,2)).sum()-np.sum(r[:,n:,n:]*l.T,axis=(1,2)).sum()
    def pair0(ga,gb):
        a,bm=s(ga),s(gb)
        d=l.D
        return (a*s(d@gb@d)+bm*s(d@ga@d)+s(ga@d)*s(d@gb)+s(gb@d)*s(d@ga))/32
    def determinant(r):
        return s(r[:,:n,:n])*s(r[:,n:,n:])-s(r[:,:n,n:])*s(r[:,n:,:n])
    def pairvec(f):
        return av((tr(f)+f)@l.D)
    def outer(x,y):
        return x[:,None]*tile(y)[None,:]
    cc,sz,ss,pair=np.zeros((4,n,V))
    Ga,Gb=np.zeros((2,b,n,n))
    e=e2=kin=dbl=0.
    for j,phase in enumerate(z):
        def real(a):
            return (wt[j]*a).real
        if reference is None:
            x=q*invd[j,:,None,:]
            x[:,:n]*=phase
            r=x@tr(q)
        else:
            r=transition
        aa,ab,ba,bb=r[:,:n,:n],r[:,:n,n:],r[:,n:,:n],r[:,n:,n:]
        na,nh,v,u=map(av,(aa,bb,ab,ba))
        nb=1-nh
        a,bm=tr(aa),np.eye(n)-bb   # physical <create_i destroy_j>
        Ga+=real(a)
        Gb+=real(bm)
        k=both(r)
        double=l.b*np.sum(na*(1-nh)+u*v)
        # Transition estimator uses the exactly equivalent Hamiltonian with U*N_up fixed.
        ez=k+U*(l.m-l.b*np.sum(na*nh-u*v))
        e+=real(ez)
        kin+=real(k)
        dbl+=real(double)
        f=l.h-U*np.block([[diag(nh),-diag(v)],[-diag(u),diag(na)]])
        p=l.I-r
        one=np.sum((f@p)*tr(f@r))
        two=U**2*b*np.sum(determinant(r)*determinant(tr(p)))
        e2+=real(ez**2+one+two)
        ad,bd=s(a),s(bm)
        adot,bdot=s(tr(a)),s(tr(bm))
        uv=s(tr(ba))*s(ab)
        vu=s(ba)*s(tr(ab))
        fluct=ad*(ident-adot)+bd*(ident-bdot)
        dev=na+nb-fill
        cc+=real(outer(dev,dev)+fluct+uv+vu)
        spin=na-nb
        zz=(outer(spin,spin)+fluct-uv-vu)/4
        sz+=real(zz)
        transverse=(ad*(ident-bdot)+bd*(ident-adot)-s(tr(ba))*s(tr(ab))-s(ba)*s(ab))/2
        ss+=real(zz+transverse)
        pair+=real(pair0(a,bm)+outer(pairvec(ba),pairvec(ab))/32)
    normal=pair0(Ga,Gb)
    gpair=pair-normal
    def spectrum(a):
        m=np.bincount(l.ridx[:n].ravel(),weights=a.ravel(),minlength=V).reshape(L,L)/n
        return np.fft.fft2(m).real
    charge,longitudinal,spin,raw,conn=map(spectrum,(cc,sz,ss,pair,gpair))
    mask=l.mask[:n]
    def clean(x):
        return float(x)
    stat={k:clean(vv) for k,vv in {
        "e":e/V,"kin":kin/V,"d":dbl/V,"variance":(e2-e*e)/V,
        "P":pair.mean(),"Q":gpair[mask].mean(),"pair_far":pair[mask].mean(),
        "normal_far":normal[mask].mean(),"N_ch":charge[2%L,0],"N_max":charge.max(),
        "S_str":spin[L//2-1,L//2],"Sz_str":longitudinal[L//2-1,L//2],
        "S_max":spin.max(),"S_AF":spin[L//2,L//2],"prob":norm/(len(z)*2-1)
    }.items()}
    stat["N_peak"]=[int(vv) for vv in np.unravel_index(charge.argmax(),charge.shape)]
    stat["S_peak"]=[int(vv) for vv in np.unravel_index(spin.argmax(),spin.shape)]
    profile=np.stack((av(Ga),av(Gb)))
    err=max(abs(e-kin-U*dbl)/V,abs(charge[0,0]),abs(longitudinal[0,0]),
            abs(spin.mean()-.75*(fill-2*dbl/V)),abs(charge.mean()-(fill+2*dbl/V-fill**2)),
            abs(longitudinal.mean()-.25*(fill-2*dbl/V)),np.max(abs(profile.mean(axis=1)-fill/2)))
    if err>1e-8:
        raise ArithmeticError(("sum rule",err))
    stat["sum_error"]=clean(err)
    arrays={"charge":charge,"longitudinal":longitudinal,"spin":spin,"raw":raw,
            "connected":conn,"density":profile,"pair":pair,"normal":normal,
            "cc":cc,"zz":sz,"ss":ss,"Ga":Ga,"Gb":Gb}
    return stat,arrays

if __name__=="__main__":
    import time
    l=Lattice()
    for pars in [(3.,-.6,0.), (0.,0.,.06), (3.,-.6,.25)]:
        w,mu=l.start(*pars)
        t0=time.perf_counter()
        st,a=measure(l,w)
        print(pars,"t",time.perf_counter()-t0,st,flush=True)
