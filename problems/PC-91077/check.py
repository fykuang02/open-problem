import numpy as np
from itertools import combinations
mx=0.
for n in (4,6):
    grid=np.exp(1j*np.pi*np.arange(2*n)/n)
    p=np.arange(n)
    t=1/(4*n*np.tan(np.pi*(p+.5)/n))
    vals=np.zeros(3)
    for q in combinations(grid,n):
        z=np.array(q)
        V=z[:,None]**p
        L=np.linalg.solve(V,z[:,None]**n*V)
        T=L*t
        wt=abs(np.linalg.det(V))**4
        vals+=wt*np.array([1,np.trace(T@T).real, np.trace(T).imag**2])
    b=-2*t@t+(2*vals[1]+8*vals[2])/vals[0]
    target=.201423761301 if n==4 else .276167588169
    assert abs(b-target)<1e-10
    print("N",n,"mean trace of square %.10f, b %.10f"%(vals[1]/vals[0],b))
    for inds in [np.arange(n),np.arange(0,2*n,2),np.r_[0:n-1,n+1]]:
        z=grid[inds]
        V=z[:,None]**p
        L=np.linalg.solve(V,z[:,None]**n*V)
        phi=np.exp(2j*np.pi*np.arange(144)/144)
        r,t=.31,.67
        u=r*phi[:,None]
        v=t*phi[None,:]
        def phase(a):
            w=np.prod(1-a[...,None]*z.conj(),axis=-1)
            return w/w.conj()
        pN=np.prod(-z)
        x,y=r*r,t*t
        S=(x**p)@(L*L.T)@(y**p)
        B=L[:,::-1]
        J=(x**p)@(B*B.conj().T)@(y**p)
        rhs=pN**2*np.mean(phase(u)*phase(v.conj())/abs(1-u*v)**2)+(x**n+y**n)*(1-(x*y)**n)/(1-x*y)
        jrhs=np.mean((1-phase(u)*phase(v).conj())/abs(u-v)**2)
        diag=np.diag(L)@(x**p)
        mx=max(mx,abs(S-rhs),abs(J-jrhs),abs(diag+pN*phase(u).mean()/(1-x)))
assert mx<1e-10
print("six grids, angular identities within 1e-10")
