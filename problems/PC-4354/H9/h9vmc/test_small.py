"""Compare every local estimator with direct Fock-space amplitudes at 2+2 on 3x3."""
from measure import *
from itertools import combinations,product
from math import sqrt
def check():
    rng=np.random.default_rng(10021)
    L=3;V=L*L;n=2
    m=jastrow(L,n,rng.normal(size=(V,V)),.42,-.13,[.08,-.11],[.07,.02])
    m.h+=rng.normal(size=m.h.shape)*.06
    # pin arbitrary exchange-symmetric anisotropic pair potentials
    R=rng.normal(size=m.W.shape)*.03
    R[np.arange(V),np.arange(V)]=0.
    m.W+=R+R.transpose(1,0,3,2)
    configs=[np.array(p) for p in product(combinations(range(V),n),repeat=2)]
    def bit(p):
        return sum(1<<int(i+V*sig) for sig,x in enumerate(p) for i in x)
    bits=[bit(p) for p in configs]
    state={}
    for v,p in zip(bits,configs):
        s,d=m.sign_log(p);state[v]=s*exp(d)
    z=sqrt(sum(w*w for w in state.values()))
    state={v:w/z for v,w in state.items()}
    def apply(v,*ops):
        sgn=1
        for i,c in ops:
            i=int(i)
            if (v>>i)&1 == c:return 0,0
            if (v&((1<<i)-1)).bit_count()%2:sgn=-sgn
            v^=1<<i
        return v,sgn
    def gram(cmap):
        mat=np.zeros((len(cmap),len(cmap)))
        keys={key:k for k,key in enumerate(sorted(set().union(*[set(u) for u in cmap])))}
        a=np.zeros((len(cmap),len(keys)))
        for i,t in enumerate(cmap):
            for j,x in t.items():a[i,keys[j]]=x
        return a@a.T
    def add(dest,w,v,*ops):
        r,sign=apply(v,*ops)
        if sign:dest[r]=dest.get(r,0.)+sign*w
    pvec=[{} for u in range(2*V)]; gvec=[{} for u in range(2*V)]; tvec=[{} for u in range(V)]
    hvec={}
    a,b=bonds(L)
    pt=np.zeros((2*V,2*V));gt=np.zeros((2,V,V));tt=np.zeros((V,V))
    eloc=[]
    for v,p in zip(bits,configs):
        c=Chain(m,rng,p);w=state[v]
        e,d=c.e();eloc.append(w*e)
        hvec[v]=hvec.get(v,0)+m.U*w*d
        for i in range(2*V):
            add(gvec[i],w,v,(i,0))
            for j in m.nn[i%V]:
                add(hvec,-w,v,(i,0),(j+V*(i//V),1))
            add(pvec[i],w/sqrt(2),v,(b[i]+V,0),(a[i],0))
            add(pvec[i],w/sqrt(2),v,(a[i]+V,0),(b[i],0))
        for i in range(V):add(tvec[i],w,v,(i,0),(i+V,1))
        g,t,q=measure(c)
        pt+=w*w*q;gt+=w*w*g;tt+=w*w*t
    ge=gram(gvec)
    diffs={'Hpsi':np.max(abs(np.array(eloc)-[hvec[v] for v in bits])),
        'G_up':np.max(abs(ge[:V,:V]-gt[0])),'G_dn':np.max(abs(ge[V:,V:]-gt[1])),
        'spin_pm':np.max(abs(gram(tvec)-tt)),'full bond Gram':np.max(abs(gram(pvec)-pt))}
    seed(4)
    c=Chain(m,rng)
    for j in range(100):
        c.step(2);c.reset()
    diffs['rebuild']=c.maxerr
    print('states',len(bits),'deviations',diffs,flush=True)
    if any(not np.isfinite(d) or d>1.e-9 for d in diffs.values()):raise ArithmeticError(diffs)
if __name__=='__main__':check()
