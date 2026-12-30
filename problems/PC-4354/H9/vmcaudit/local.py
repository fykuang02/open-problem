"""Independent Fock signs and determinant ratios for final configurations of stream zero."""
import os
os.environ['NUMBA_DISABLE_JIT']='1' # run the measured code without writing JIT caches
from starts import SOURCE,model,np,load,SHA,require,V
import measure
from math import exp
x,y=divmod(np.arange(V),16)
dist=((x[:,None]-x+8)%16-8)**2+((y[:,None]-y+8)%16-8)**2
nei=[np.flatnonzero(row==1) for row in dist]
hops=np.array([(i,int(j)) for i,ns in enumerate(nei) for j in ns])
a=np.repeat(np.arange(V),2);b=np.where(np.arange(2*V)%2==0,(a+16)%256,16*(a//16)+(a+1)%16)
def check(tag):
    _,num,(g0,gd),vq,vs=model(tag)
    F=np.array(num).reshape(V,V)
    qmat=np.zeros_like(F);smat=np.zeros_like(F)
    for d,v in vq.items():qmat[dist==d]=v
    for d,v in vs.items():smat[dist==d]=v
    def jast(u,d):
        q=u+d-.875; s=u-d;dou=u*d;hol=(1-u)*(1-d)
        return -g0*dou.sum()-gd*(dou[hops[:,0]]@hol[hops[:,1]])-0.5*(q@qmat@q+s@smat@s)
    def amplitude(n):
        sign,val=np.linalg.slogdet(F[np.ix_(np.flatnonzero(n[0]),np.flatnonzero(n[1]))])
        return sign,val+jast(*n)
    with np.load(SOURCE/'frozen'/(tag+'_000.npz')) as data:
        pos=data['end_pos']
        value=data['energies'][-1,0]
        n=np.unpackbits(data['mag'][:,-1],axis=1).astype(float)
    for i in range(2):require(np.array_equal(np.sort(pos[i]),np.flatnonzero(n[i])),'end positions')
    # Direct Jordan-Wigner parity for the adjoint operator acting on the observed ket.
    nz=n.flatten()
    s0,a0=amplitude(n)
    require(s0!=0,'starting amplitude')
    def ratio(*ops):
        z=nz.copy();sg=1
        for spin,site,create in ops:
            p=V*spin+site
            if z[p]==create:return 0.
            if int(z[:p].sum())%2:sg=-sg
            z[p]=create
        s,v=amplitude(z.reshape(2,V))
        return s0*s*sg*exp(v-a0)
    m=load(tag[3:],int(tag[1]))
    c=measure.Chain(m,None,pos)
    errJ=abs(m.log_j(c.s)-jast(*n))
    g,t,pp=measure.measure(c)
    # Every nearest-neighbor hop on this configuration.
    E=8*(n[0]@n[1])
    errG=0.
    for spin in range(2):
        for u,v in hops:
            z=ratio((spin,u,0),(spin,v,1))
            errG=max(errG,abs(z-g[spin,u,v]))
            E-=z
    # Spin and pair moves with contacts, exchanges, and fully disjoint supports.
    rng=np.random.default_rng(87623)
    left=np.flatnonzero(n[0]>n[1]);right=np.flatnonzero(n[1]>n[0])
    errT=0.
    for i in left[::3]:
        for j in (i,rng.choice(right)):
            z=ratio((0,i,0),(1,i,1),(1,j,0),(0,j,1))
            errT=max(errT,abs(z-t[i,j]))
    errP=0.; nonzero=0; count=0
    for l in np.flatnonzero(n[0,a]*n[1,b]+n[0,b]*n[1,a])[::4]:
        for r in (l,l^1,rng.integers(2*V),rng.integers(2*V)):
            val=0.
            for i,k in ((a[l],b[l]),(b[l],a[l])):
                for j,w in ((a[r],b[r]),(b[r],a[r])):
                    val+=.5*ratio((1,k,0),(0,i,0),(0,j,1),(1,w,1))
            errP=max(errP,abs(val-pp[l,r]))
            nonzero+=int(val!=0.)
            count+=1
    er=max(abs(value-E),abs(c.e()[0]-E))
    print(tag,'J %.3g E_total %.3g G %.3g S+- %.3g P %.3g pair trials %d/%d nonzero'%(errJ,er,errG,errT,errP,nonzero,count),flush=True)
    require(max(errJ,er,errG,errT,errP)<1.e-7,tag)
if __name__=='__main__':
    for s in SHA:check(s)
