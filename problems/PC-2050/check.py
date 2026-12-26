"""Exact finite block construction and numerical checks for periodic and antiperiodic chains."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def blocks(n,eta,J):
    # Clifford matrices acting directly on bit strings, without using boundary parity.
    v=np.arange(1<<n)
    def gamma(a,x):
        wraps,b=divmod(a,2*n)
        j=b//2
        signs=np.array([(-1)**int(z).bit_count() for z in x & ((1<<j)-1)])
        y=x^(1<<j)
        amp=(1j*(1-2*((x>>j)&1)) if b%2 else 1)
        return y,signs*amp*(eta**wraps)
    full=np.zeros((len(v),len(v)),dtype=complex)
    for r,t in J.items():
        for a in range(2*n):
            y=v
            u=np.ones(len(v),dtype=complex)
            for b in (a+2*r+1,a+2*r,a+1,a):
                y,s=gamma(b,y)
                u*=s
            full[y,v]+=t*u
    assert abs(full.imag).max()<1e-12
    assert np.allclose(full,full.conj().T)
    out=[]
    for i in (0,1):
        for j in (0,1):
            vv,H=spin(n,i,j,eta,J)
            assert np.allclose(full[np.ix_(vv,vv)],H.toarray())
            out.append(np.linalg.eigvalsh(H.toarray()))
    d=np.sort(np.concatenate(out))
    if eta==1:
        assert np.max(np.ptp(d.reshape(-1,4),axis=1))<1e-10
    count=np.sum(abs(d-d[0])<1e-9)
    assert count==(4 if eta==1 else (2 if n%4 else 1))
    return d[0],count


def spin(n,a,b,eta,J):
    possible=np.arange(1<<n)
    bits=(possible[:,None]>>np.arange(n))&1
    v=possible[(bits[:,::2].sum(1)%2==a)&(bits[:,1::2].sum(1)%2==b)]
    z=1-2*bits[v]
    diag=np.zeros(len(v))
    rows=np.arange(len(v))
    row=[rows]
    col=[rows]
    vals=[diag]
    for r,t in J.items():
        twist=np.ones(n)
        twist[-1]=-eta*(-1)**(a+b)
        diag-=t*np.sum(z*np.roll(z,-r,axis=1),axis=1)
        for j in range(n):
            k=(j+r)%n
            flips=(1<<j)^(1<<((j+1)%n))^(1<<k)^(1<<((k+1)%n))
            row.append(rows)
            col.append(np.searchsorted(v,v^flips))
            vals.append(np.full(len(v),-t*twist[j]*twist[k]))
    return v,coo_matrix((np.concatenate(vals),(np.concatenate(row),np.concatenate(col))),
                        shape=(len(v),len(v))).tocsr()


def order(n):
    def pair(a,b):
        v,H=spin(n,a,b,1,{1:1.})
        E,X=eigsh(H,k=2,which='SA',v0=np.random.default_rng(123).normal(size=len(v)),tol=1e-12)
        return v,E,abs(X[:,0]),H
    v,E,x,H=pair(1,0)
    w,F,y,K=pair(0,1)
    assert np.max(abs(E-F))<1e-8
    z=(x*x)@(1-2*(v&1))
    if n%4==0:
        assert abs(z)<1e-9
    m=[]
    for j in range(n):
        mask=(1<<j)^(1<<((j+1)%n))
        m.append(x@y[np.searchsorted(w,v^mask)])
    assert np.ptp(m)<1e-9 and m[0]>0
    print('N=%2d gap=%.7f  m=%.7f  |z|=%.7f'%(n,E[1]-E[0],m[0],abs(z)))


for n in (6,8,10):
    for J in [{1:1.},{1:1.,2:.23},{1:-1.}]:
        p,d=blocks(n,1,J)
        a,e=blocks(n,-1,J)
        assert p>a+1e-8
        print('N=%d J=%s periodic %d anti %d excess=%.7f'%(n,J,d,e,p-a))
for n in range(6,19,2):
    order(n)
