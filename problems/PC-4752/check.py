"""Track the two dimer modes of strongly detuned random extensions."""
import numpy as np
from scipy.optimize import root
rng=np.random.default_rng(4752)
for n in (2,18,54):
    a=n//2-1
    d=rng.uniform(7,14,n);d[a:a+2]=[0,1]
    j=np.ones(n-1)
    if n>2:j[[a-1,a+1]]=.14
    H=np.diag(d)+np.diag(j,1)+np.diag(j,-1)
    E,U=np.linalg.eigh(H)
    for i in (0,1):
        u=U[:,i]
        gap=min(np.abs(np.delete(E,i)-E[i]))
        t=U.T@(u**3)
        A=4*sum(t[l]**2/(E[l]-E[i]) for l in range(n) if l!=i)
        def ip(g):
            def eq(z):
                v=z[:-1]
                return np.r_[H@v-g*v**3-z[-1]*v,v@v-1]
            f=root(eq,np.r_[u,E[i]],tol=1e-12)
            assert np.linalg.norm(eq(f.x))<1e-10
            return sum(f.x[:-1]**4)
        h=1.e-4
        B=(ip(h)-ip(-h))/(2*h)
        assert abs(A-B)<1e-7 and A*(-1)**i>.06
        assert abs(ip(h)-ip(0)-h*A)<=300*(h/gap)**2
        print(n,i,'gap %.5f slope %.9f secant %.9f'%(gap,A,B))
