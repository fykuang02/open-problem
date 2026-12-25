"""Check the Schur channel and the separation and gap bounds independently."""
import numpy as np
from itertools import product
from scipy.stats import unitary_group
from scipy.linalg import eigvals
from threadpoolctl import threadpool_limits

def kron(xs):
    r=np.array([[1.]])
    for x in xs:r=np.kron(r,x)
    return r

def test(q):
    rng=np.random.default_rng(15262+q)
    d=np.sqrt(2/(q*(q-1)))*np.array([1.]*(q-1)+[1.-q])
    D=[np.diag(np.exp(-.5j*x*d)) for x in (d[0],d[-1])]
    R=unitary_group.rvs(q,random_state=rng)
    A=unitary_group.rvs(q,random_state=rng)
    Y=np.zeros((q,q));Y[0,-1]=Y[-1,0]=1.
    Y[:-1,-1]=1.;Y[-1,:-1]=1.
    Q=np.diag(1.-Y.ravel())
    U=np.kron(R,R.conjugate())
    K=np.zeros_like(U)
    for j in range(q):
        V=np.linalg.matrix_power(U,j)
        K+=V.conjugate().T@(np.eye(q*q)-Q)@V
    kappa=np.linalg.eigvalsh(K)[1]
    assert kappa>1.e-8
    print('q',q,'local kappa',round(kappa,8))
    for t in (1,2,3):
        n=q**t
        words=list(product(range(2),repeat=t))
        X=np.eye(q);X[-1,0]=1.;X[-1,-1]=.05
        def word(w,A):
            v=np.eye(q)
            for a in w:v=D[a]@A@v
            return v
        B=np.array([word(w,X)[[0,-1],0] for w in words])
        S=B[:,0,None]*B[None,:,1]-B[:,1,None]*B[None,:,0]
        assert np.min(np.abs(S)[~np.eye(len(B),dtype=bool)])>=.05**(t-1)
        T=np.array([word(w,A) for w in words]).reshape(len(words),-1)
        C=T@T.conjugate().T/q
        gap=1-np.max(abs(C-np.eye(len(words)))**2)
        labels=[sum((a==q-1)*2**(t-1-j) for j,a in enumerate(s)) for s in product(range(q),repeat=t)]
        M=C[np.ix_(labels,labels)]
        # Direct ordered collisions, retaining the ancilla until the end.
        Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        full=np.kron(Z,np.eye(q)/q)
        G=np.kron(R,np.eye(q))@np.diag(np.exp(-.5j*np.kron(d,d)))@np.kron(np.eye(q),A)
        for j in range(t):
            perm=[i for i in range(t+1) if i!=j and i!=t]+[j,t]
            idx=np.arange(n*q).reshape([q]*(t+1)).transpose(perm).ravel()
            V=np.kron(np.eye(n//q),G)
            full[np.ix_(idx,idx)]=V@full[np.ix_(idx,idx)]@V.conjugate().T
        out=np.trace(full.reshape(n,q,n,q),axis1=1,axis2=3)
        r=kron([R]*t)
        assert np.max(abs(out-r@(M*Z)@r.conjugate().T))<1.e-11
        if n<=28:
            Mmat=np.kron(r,r.conjugate())*M.ravel()
            observed=1-sorted(abs(eigvals(Mmat)))[-2]
            lower=gap*kappa/(2*sum((1+2*j)**2 for j in range(q)))
            print('t',t,'gap',round(observed,8),'lower %.4g'%lower)
            assert 0<lower<=observed+1.e-11
        else:print('t',t,'direct channel and word witnesses checked')
with threadpool_limits(limits=1):
    for q in (2,3,4):test(q)
