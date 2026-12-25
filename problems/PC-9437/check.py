"""Small-t transfer and twist tests. Requires NumPy and SciPy."""
from itertools import permutations
from functools import reduce
import numpy as np
from scipy.linalg import expm

def perm(p):
    d = 2**len(p)
    return np.eye(d).reshape((2,)*len(p)+(d,)).transpose(
        list(p)+[len(p)]).reshape(d,d)

def gate(x,a,b,z):
    X = np.array([[0.,1.],[1.,0.]])
    Y = np.array([[0.,-1.j],[1.j,0.]])
    Z = np.diag([1.,-1.])
    U = expm(1.j*((np.pi/4+a*x)*np.kron(X,X)
                  + (np.pi/4+b*x)*np.kron(Y,Y) + z*np.kron(Z,Z)))
    return U.reshape(2,2,2,2).transpose(2,0,3,1).reshape(4,4)

def test(t):
    d=4**t
    R=perm([2*t-1]+list(range(2*t-1)))
    S=R@R
    I=np.eye(d)
    # The Haar image is spanned by permutations separately on each sublattice.
    A=np.stack([perm(q).ravel() for q in permutations(range(t))],axis=1)
    U,s,_=np.linalg.svd(A,full_matrices=False)
    W=U[:,s>1e-10].T.reshape(-1,2**t,2**t)
    shuffle=perm([i for pair in zip(range(t),range(t,2*t)) for i in pair])
    B=np.array([shuffle@np.kron(u,v)@shuffle.T for u in W for v in W])
    basis=B.reshape(len(B),-1)
    def project(X):
        return basis@X.ravel()
    def matrix(K):
        return ((K@B@K.conj().T).reshape(len(B),-1)@basis.T).T
    def f(k,h):
        num=den=0.j
        for r in range(t):
            g=np.gcd(r,t)
            c=np.exp(-2j*np.pi*r*k/t)
            num+=c*np.trace(np.linalg.matrix_power(h,t//g))**g
            den+=c*4.**g
        return num/den
    print('t =',t,'Haar image dimension =',len(B))
    for x in (0.,0.03,0.015,0.0075):
        u=gate(x,.37,-.12,.23)
        v=gate(x,.29,.18,.13)
        G=reduce(np.kron,[u]*t)
        H=R@reduce(np.kron,[v]*t)@R.T
        T=matrix(H)@matrix(G)
        ev=np.linalg.eigvals(T)
        if x==0.:
            assert sum(abs(ev-1)<1.e-9)==t
            print('largest remaining modulus %.8f'%max(abs(ev[abs(ev-1)>1e-9])))
        for k in range(t):
            P=sum(np.exp(-2j*np.pi*r*k/t)*np.linalg.matrix_power(S,r)
                  for r in range(t))/t
            p=project(P)/np.sqrt(np.trace(P))
            assert abs(np.vdot(p,p)-1)<1e-11
            # Restrict by both left and right momentum, then pick nearest 1.
            C=((P@B@P).reshape(len(B),-1)@basis.T).T
            e,Y=np.linalg.eigh(C)
            Y=Y[:,e>.5]
            lam=min(np.linalg.eigvals(Y.conj().T@T@Y),key=lambda z:abs(z-1))
            approx=f(k,u@u.conj().T)+f(k,v.conj().T@v)-1.
            assert abs(f(k,u@u.conj().T)-np.trace(P@G@G.conj().T)/np.trace(P))<1e-11
            assert abs(f(k,v.conj().T@v)-np.trace(P@H.conj().T@H)/np.trace(P))<1e-11
            assert abs(lam-approx)<10*x**4+1.e-11
            if x:
                print('x=%.4f k=%d branch=% .11f  |error|/x^4=%.6f'
                      %(x,k,lam.real,abs(lam-approx)/x**4))
        if t>2:
            # Zero twist at width two has its first possible perturbation at ceil(t/2).
            moment=np.vdot(project(I),T@project(I))/d
            h=u@u.conj().T-np.eye(4)
            g=v.conj().T@v-np.eye(4)
            # At width two a nonempty Pauli path requires the full inter-layer ring.
            corr=np.vdot(project(R@reduce(np.kron,[g]*t)@R.T),
                         project(reduce(np.kron,[h]*t)))/d
            assert abs(moment-1-corr)<1.e-11
    print('all assertions passed')

for t in (2,3):
    test(t)
