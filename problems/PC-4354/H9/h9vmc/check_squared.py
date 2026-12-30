"""Independent bit-sign applications of H on a full 3x3 problem, including nodes."""
from squared import *
from itertools import product,combinations
def test(nodes):
    L=3;V=9;n=2
    rng=np.random.default_rng(122572)
    mat=rng.normal(size=(V,V))
    if nodes:
        mat=rng.integers(-2,3,size=(V,V)).astype(float)
        mat[2]=mat[0]
    m=jastrow(3,2,mat,1.2,-.24,[.23,-.085],[.16,.093],U=8.)
    m.h+=rng.normal(size=m.h.shape)*.13
    R=rng.normal(size=m.W.shape)*.035
    R[np.arange(V),np.arange(V)]=0
    m.W+=R+R.transpose(1,0,3,2)
    configs=[np.array(p) for p in product(combinations(range(V),n),repeat=2)]
    bits=[sum(1<<int(i+V*spin) for spin,v in enumerate(p) for i in v) for p in configs]
    ix={v:i for i,v in enumerate(bits)}
    shift=-4.21
    def apply(u):
        out=np.zeros(len(u))
        for b,w in zip(bits,u):
            out[ix[b]]+=(m.U*(b&(b>>V)).bit_count()-shift)*w
            for i in range(2*V):
                if not (b>>i)&1:continue
                for v in m.nn[i%V]:
                    j=int(v)+V*(i//V)
                    if (b>>j)&1:continue
                    c=b^(1<<i);d=c^(1<<j)
                    parity=((b&((1<<i)-1)).bit_count()+(c&((1<<j)-1)).bit_count())&1
                    out[ix[d]]+=(1 if parity else -1)*w
        return out
    def weight(p):
        (i,k),(j,l)=p
        return (mat[i,j]*mat[k,l]-mat[i,l]*mat[k,j])*exp(m.log_j(occup(V,p)))
    w=np.array([weight(p) for p in configs]);w/=np.linalg.norm(w)
    H=apply(w);Q=apply(H)
    val=np.array([local(Chain(m,None,p),shift) if u!=0 else (0,0) for p,u in zip(configs,w)])
    mask=w!=0
    loss=float(H[~mask]@H[~mask])
    diff=max(np.max(np.abs(w[mask]*val[mask,k]-q[mask])) for k,q in enumerate((H,Q)))
    gap=max(abs(w**2@val[:,1]-H@H),abs(w**2@(val[:,0]**2)+loss-H@H))
    print('3x3',len(w),'nodes',sum(~mask),'max component error',diff,'expectation error',gap,'lost term',loss,flush=True)
    if not max(diff,gap)<1.e-9 or (nodes and loss<.01):raise ArithmeticError
if __name__=='__main__':
    test(False);test(True)
    t=perf_counter()
    z=sample(load('Stripe',1),HOME/'frozen'/'L1_Stripe_000.npz')
    print('80 measurements',perf_counter()-t,'max linear discrepancy',np.max(abs(z[:,3])))
