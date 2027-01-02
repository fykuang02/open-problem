"""Finite checks for the half-mass margin and the isolated-state pairing step."""
import numpy as np
rng = np.random.default_rng(9719)
n = 15
A = np.roll(np.eye(n),1,axis=1)
A += A.T.copy()
v = rng.uniform(-.25,.25,(n,n))
H = np.kron(A,np.eye(n))+np.kron(np.eye(n),A)+np.diag(v.ravel())
e,U = np.linalg.eigh(H)
count = 0
for j in range(0,len(e),3):
    psi = abs(U[:,j].reshape(n,n))
    x,y = np.unravel_index(np.argmax(psi),psi.shape)
    for r in [1,2]:
        i,k = x,y
        start = psi[x,y]
        while i<=x+r:
            options = [(i+1,k),(i+2,k),(i+1,k+1),(i+1,k-1)]
            a,b = max(options,key=lambda u:psi[u[0]%n,u[1]%n])
            assert psi[a%n,b%n]*(abs(e[j])+abs(v[(i+1)%n,k%n])+3) >= psi[i%n,k%n]-1e-12
            i,k = a,b
        assert r<i-x<=r+2 and abs(k-y)<=2*r+1
        assert psi[i%n,k%n] >= start/(abs(e[j])+.25+3)**(2*r+1)-1e-12
        count += 1
    u = U[:,j]+1e-6*U[:,(j+1)%len(e)]
    u /= np.linalg.norm(u)
    gap = min(abs(np.delete(e,j)-e[j]))
    residual = np.linalg.norm(H@u-e[j]*u)
    assert np.linalg.norm(u-U[:,j]) <= 2*residual/gap+1e-12
print(count,"outward paths and",count//2,"residual-to-vector bounds passed")
