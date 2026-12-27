"""Check projected and ordinary currents, both dual bounds and scaling on finite XXX rings."""
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[var]="1"
import numpy as np
from numpy.linalg import norm, solve
X=np.array([[0,1],[1,0]],complex)/2
Y=np.array([[0,-1j],[1j,0]],complex)/2
Z=np.diag([1.,-1.])/2
def site(op,i):
    return np.kron(np.kron(np.eye(2**i),op),np.eye(2**(N-i-1)))
rng=np.random.default_rng(8728)
cnt=0
for N in (3,4):
    dim=2**N
    x,y,z=([site(op,i) for i in range(N)] for op in [X,Y,Z])
    H=sum(a[i-1]@a[i] for a in (x,y,z) for i in range(N))
    J=[x[i]@y[(i+1)%N]-y[i]@x[(i+1)%N] for i in range(N)]
    L=np.kron(H,np.eye(dim))-np.kron(np.eye(dim),H.T)
    one=np.eye(len(L))
    def v(B):return B.reshape(-1)/np.sqrt(dim)
    def dot(a,b):return np.vdot(a,b).real
    for r in range(N):
        k=2*np.pi*r/N
        def ft(a):return v(sum(np.exp(-1j*k*i)*a[i] for i in range(N))/np.sqrt(N))
        n,j=ft(z),ft(J)
        assert norm(1j*L@n-(np.exp(-1j*k)-1)*j)<1e-12
        chi=dot(n,n)
        assert abs(chi-.25)+abs(dot(j,j)-.125)+abs(np.vdot(n,j))<1e-12
        q=one-n[:,None]*n.conj()[None,:]/chi
        A=q@L@q
        d2=4*np.sin(k/2)**2
        for ell in [1.7,4,11]:
            T=ell**1.5
            s=1/T
            c=s*s*one+L@L
            D=s*dot(j,solve(c,j))/chi
            F=s*dot(j,solve(s*s*one+A@A,j))/chi
            R=np.vdot(n,solve(one-1j*T*L,n))/chi
            assert abs(R-1/(1+T*d2*F))<3e-11
            assert abs(1-R-d2*D/s)<3e-11
            g=solve(c,L@j)
            def cost(b):return norm(j-L@b)**2+s*s*norm(b)**2
            def lower(b):return abs(np.vdot(b,j))**2/(norm(b)**2+T*T*norm(L@b)**2)
            assert abs(cost(g)-s*chi*D)<3e-11
            assert abs(lower(solve(c,j))-cost(g))<3e-11
            b=rng.normal(size=len(n))+1j*rng.normal(size=len(n))
            assert lower(b)-1e-12<=cost(g)<=cost(b)+1e-12
            if r:assert abs(2*chi*(1-R)/(ell**2*d2)-2*ell*cost(g))<3e-11
            cnt+=1
print("XXX rings 3,4: all",cnt,"momentum/scale cases passed")
print("Continuity, two resolvents, primal and dual objectives, cut normalization")
