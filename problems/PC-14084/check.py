"""Compare a full odd-time dual transfer, the compressed generator, and its leading correction."""
import numpy as np
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
from math import exp,pi

def elements(t):
    return [tuple((a*i+b)%t for i in range(t)) for a in (1,-1) for b in range(t)]

def entry(q):
    todo=set(range(len(q)));sizes=[]
    while todo:
        i=min(todo);n=0
        while i in todo:
            todo.remove(i);n+=1;i=q[i]
        sizes.append(n)
    return 2.**(len(sizes)-len(q)),sum(n*n for n in sizes)/len(q)

def matrices(t):
    perm=elements(t);n=len(perm)
    G=np.zeros((n,n));B=G.copy()
    for i,r in enumerate(perm):
        inv=np.argsort(r)
        for j,s in enumerate(perm):
            g,c=entry(inv[list(s)])
            G[i,j]=g;B[i,j]=g*c
    return G,B

def crossover(t,x):
    G,B=matrices(t)
    vals=eigh(B,G,eigvals_only=True)
    return np.mean(np.exp(-x*vals))

def direct(t):
    # Build the Gram matrices directly from every word and its total magnetization.
    P=np.array(elements(t))
    G=np.zeros((2*t,2*t));B=G.copy()
    for a in range(1<<t):
        s=1-2*((a>>np.arange(t))&1)
        y=s[P]@(2**np.arange(t))
        z=y[:,None]==y
        G+=z;B+=int(sum(s))**2*z/t
    g,b=matrices(t)
    assert np.allclose(G/2**t,g) and np.allclose(B/2**t,b)

def small(x):
    # t=3 uses the support of the singular Gram, with five independent permutations.
    t=3;g,b=matrices(t)
    a,V=np.linalg.eigh(g)
    mask=a>1.e-8
    assert sum(mask)==5
    Q=V[:,mask]/np.sqrt(a[mask])
    target=np.mean(np.exp(-x*np.linalg.eigvalsh(Q.T@b@Q)))
    print("t=3 compressed prediction",round(target,8))
    X=np.array([[0,1],[1,0]]);r=(np.eye(2)+1j*X)/np.sqrt(2)
    R=np.kron(r,np.kron(r,r))
    w=np.array([1,-1,-1,-1,-1,-1,-1,1])
    m=np.array([t-2*i.bit_count() for i in range(2**t)])
    u=R*(w*np.exp(-.19j*m))
    D=np.kron(u,u.conj())
    a=m[:,None];b=m[None,:]
    def trace(L,scale):
        E=np.exp(-.7**2/2*(a-b)**2-scale/(L*t)*a*b)
        return np.trace(np.linalg.matrix_power(D*E.ravel(),L)).real
    for L in (100,1000,10000):
        ratio=trace(L,x)/trace(L,0)
        print("full t=3",L,round(ratio,8))
    assert abs(ratio-target)<.001

if __name__=='__main__':
    with threadpool_limits(limits=1):
        for t in (7,9,11):direct(t)
        x=.9
        small(x)
        print('t   crossover    (exp(x)*F-1)/(t*2^(1-t))   prediction')
        for t in (7,9,11,15,21,27,33):
            val=crossover(t,x)
            scaled=(exp(x)*val-1)/(t*2.**(1-t))
            a=1-1/t
            pred=a*x+(a*x)**2/2
            print(t,round(val,11),round(scaled,6),round(pred,6))
        assert abs(scaled-pred)<.001
