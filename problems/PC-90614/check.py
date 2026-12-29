import numpy as np
# Two momentum levels, omega = 0,2. Spin tensor factors suffice for even terms.
U=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
W=np.eye(4)
W[1:3,1:3]=U
W[-1,-1]=np.linalg.det(U)
n=[np.diag([(j>>k)&1 for j in range(4)]) for k in range(2)]
I=np.eye(4)
m=[W.T @ a @ W for a in n]
V=sum(np.kron(a,a) for a in m)
obs=[np.kron(a,I) for a in n]
H0=2*(obs[1]+np.kron(I,n[1]))
entropy=lambda x: np.mean(-x*np.log(x)-(1-x)*np.log(1-x))
change=[]
for b in [.2,1.,-1.8]:
    ev=np.array([0.,2.])
    f=1/(1+np.exp(-.3+b*ev))
    P=np.prod([np.where(a.diagonal(),u,1-u) for a,u in zip(n,f)],axis=0)
    for lam in [.04,-.4,1.]:
        E,B=np.linalg.eigh(H0+lam*V)
        for t in [.2,1.,9.,100.]:
            R=(B*np.exp(-1j*E*t))@B.T
            rho=(R*np.kron(P,P))@R.conj().T
            mean=lambda a: np.trace(a@rho).real
            g=np.array([mean(a) for a in obs])
            z=mean(V)/2-np.mean(f)**2
            x=np.mean((g-f)**2)**.5
            change.append(x)
            assert abs(np.sum(g-f))<1e-11
            assert abs(np.dot(ev,g-f)+lam*z)<1e-11
            assert entropy(g)-entropy(f)+1e-11>=z*z
            assert x<=abs(b*lam)/32**.5+1e-11
assert max(change)>.001
print("passed",len(change),"quenches and observation times")
print("largest observed rms occupation change %.8f" % max(change))
