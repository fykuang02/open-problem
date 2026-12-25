"""Disorder-resolved finite-size XXZ experiment, S=Pauli/2."""
import os
for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh

def chain(L):
    basis = np.array([i for i in range(1<<L) if i.bit_count() == L//2])
    z = (1-2*((basis[:,None] >> np.arange(L)) & 1)).astype(float)
    u,v = [],[]
    for j in range(L):
        k=(j+1)%L
        rows = np.flatnonzero(z[:,j] != z[:,k])
        bits = basis[rows] ^ ((1<<j) | (1<<k))
        u.extend(rows)
        v.extend(np.searchsorted(basis,bits))
    dim = len(basis)
    flips = coo_matrix((np.full(len(u),.5),(u,v)),(dim,dim)).tocsc()
    zz = .5*(z*np.roll(z,1,axis=1)).sum(axis=1)
    return basis,z,flips,zz
def matrix(ch,w):
    basis,z,flips,zz = ch
    return flips + diags(zz+.5*(z@w))

# x=1/4; integer block at L=8 and 12, midpoint interpolation at 10 and 14.
# The other lengths provide a grid-refinement test, not new exact x values.
sizes = [8,10,12,14]
counts = [160,160,160,24]
Ws = np.array([.75,1.,1.5,2.,2.5,3.,4.,5.])
rng = np.random.default_rng(10132)
draws = rng.uniform(-1,1,size=(max(counts),max(sizes)))
start_vectors = {L:rng.normal(size=len(chain(L)[0])) for L in sizes}
def cut_maps(basis,L,r):
    # One matrix per charge sector; rows and columns have fixed Hamming weights.
    splits = []
    for a in range(r+1):
        left=np.array([i for i in range(1<<r) if i.bit_count()==a])
        right=np.array([i for i in range(1<<(L-r)) if i.bit_count()==L//2-a])
        splits.append(left[:,None]+(right[None,:]<<r))
    return [np.stack([np.searchsorted(basis, ((x<<j)&((1<<L)-1))|(x>>(L-j)))
                      for j in range(L)]) for x in splits]

def measure(V, maps):
    # V columns in ascending energy. Shape (pairs, cuts) after final sum.
    charge, diag, full = 0.,0.,0.
    for s in maps:
        psi = V.T.copy()[:,s]
        rho = psi @ psi.swapaxes(-1,-2)
        diff = np.diff(rho,axis=0)
        d = np.diagonal(diff,axis1=-1,axis2=-2)
        charge += np.abs(d.sum(axis=-1))
        diag += np.abs(d).sum(axis=-1)
        full += np.abs(np.linalg.eigvalsh(diff)).sum(axis=-1)
    assert (full <= 2+1e-9).all() and (diag <= full+1e-9).all() and (charge <= diag+1e-9).all()
    return np.array([v.mean()/2 for v in (charge,diag,full)])

def run(L,count):
    ch = chain(L)
    blocks = sorted(set([L//4,(L+3)//4]))
    maps = [cut_maps(ch[0],L,r) for r in blocks]
    out = []
    for ix,row in enumerate(draws[:count,:L]):
        data=[]
        for w in Ws:
            H=matrix(ch,w*row)
            E,V=eigsh(H,k=20,sigma=0.,v0=start_vectors[L],tol=2e-11)
            assert np.all(np.diff(E)>0)
            assert np.linalg.norm(H@V-V*E) < 1e-8
            assert np.linalg.norm(V.T@V-np.eye(20)) < 1e-8
            if L<=10 and ix==0:
                es=eigh(H.toarray(),eigvals_only=True)
                assert np.allclose(E,np.sort(es[np.argsort(abs(es))[:20]]),atol=1e-10,rtol=0.)
            vals=np.stack([measure(V,m) for m in maps])
            data.append(np.stack([vals[0],vals.mean(axis=0),vals[-1]]))
        out.append(data)
    return np.array(out)

def first(curve):
    # First grid change from strictly negative to nonnegative.
    for i in range(len(Ws)-1):
        a,b=curve[i:i+2]
        if a<0<=b:
            return Ws[i]-a*(Ws[i+1]-Ws[i])/(b-a)
    return np.nan

def report(values):
    print("Delta=2, x=1/4, randomized rounding, 20 closest eigenvalues to 0")
    print("W, then charge TV, Z-string TV, trace distance, SE of trace distance")
    for L,n,v in zip(sizes,counts,values):
        print(f"L={L} disorders={n}")
        for w,m,se in zip(Ws,v[:,:,1].mean(0),v[:,:,1,2].std(axis=0,ddof=1)/np.sqrt(n)):
            print(" ".join(f"{y:.4f}" for y in [w,*m,se]))
    boot=np.random.default_rng(12319)
    def summary(sample):
        exact=first(sample)
        vals=np.array([first(v) for v in reps])
        finite=vals[np.isfinite(vals)]
        frac=len(finite)/len(vals)
        q=np.quantile(finite,[.05,.95]) if len(finite) else [np.nan]*2
        return f"{exact:.3f} ({q[0]:.3f},{q[1]:.3f}) hit={frac:.3f}"
    print("W at D=1/2. Estimate, 5-95 percentiles among bracketed draws, bracket fraction")
    for L,v in zip(sizes,values):
        f=v[:,:,1,2]-.5
        reps=f[boot.integers(len(f),size=(3000,len(f)))].mean(1)
        print(L,summary(f.mean(0)))
    print("Size crossings, rounded. Paired prefix bootstrap, then floor-only and ceil-only roots")
    for i,j in [(0,1),(1,2),(2,3),(0,2),(1,3)]:
        x,y=values[i],values[j]
        # Prefix draws shared, remaining smaller-chain draws independently resampled.
        a=len(y)
        b=len(x)-a
        take=boot.integers(a,size=(3000,a))
        xm=x[:a,:,1,2][take].sum(1)
        if b:
            xm+=x[a:,:,1,2][boot.integers(b,size=(3000,b))].sum(1)
        reps=y[:,:,1,2][take].mean(1)-xm/len(x)
        m=y.mean(0)[:,:,2]-x.mean(0)[:,:,2]
        print(sizes[i],sizes[j],summary(m[:,1]),"floor %.3f ceil %.3f"%(first(m[:,0]),first(m[:,2])))
    print("Aligned L=8,12 roots for charge, measured Z strings and full")
    diff=values[2].mean(0)[:,1]-values[0].mean(0)[:,1]
    print(" ".join(f"{first(v):.3f}" for v in diff.T))

    # Paired resampling of the entire size sequence. All levels and all cuts
    # for a realization travel together. The first 24 include 14-site data.
    a=counts[-1]
    order=np.hstack([boot.integers(a,size=(3000,a)),boot.integers(a,counts[0],size=(3000,counts[0]-a))])
    samples=[v[:,:,1,:][order[:,:len(v)]].mean(1) for v in values]
    print("Bootstrap contrasts, 5-95 percentiles and valid fraction")
    def roots(v):
        return np.array([first(row) for row in v])
    def contrast(name,v):
        inc=v[np.isfinite(v)]
        bounds=np.quantile(inc,[.05,.95])
        print(name,"%.3f %.3f %.3f"%(bounds[0],bounds[1],len(inc)/len(v)))
    s=samples[2]-samples[0]
    contrast("aligned charge minus full",roots(s[:,:,0])-roots(s[:,:,2]))
    contrast("aligned Z minus full",roots(s[:,:,1])-roots(s[:,:,2]))
    pairs=[roots(b[:,:,2]-a[:,:,2]) for a,b in zip(samples,samples[1:])]
    contrast("size drift I",pairs[1]-pairs[0])
    contrast("size drift II",pairs[2]-pairs[1])
if __name__=="__main__":
    results = [run(L,n) for L,n in zip(sizes,counts)]
    report(results)
