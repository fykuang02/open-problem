"""Check inverse overlap normalization, gaps and time averaging on small matrices."""
import numpy as np

rng=np.random.default_rng(15300)
for k in (2,3,8,17):
    p=rng.uniform(.3,2,k)
    p/=p.sum()
    E=np.eye(k+1)
    z=E[:,:k]@np.sqrt(p)
    P=E[:,:k]@E[:,:k].T
    D=np.eye(k+1)-P
    for i in range(k-1):
        j=i+1
        B=rng.normal(size=P.shape)
        B[i,j]=abs(B[i,j])+.05
        B/=np.linalg.norm(B)
        C=np.outer(E[i],E[i])@B@np.outer(E[j],E[j])
        u,s,v=np.linalg.svd(C)
        polar=np.outer(u[:,0],v[0])
        proj=(p[j]*np.outer(E[i],E[i])+p[i]*np.outer(E[j],E[j])
              -np.sqrt(p[i]*p[j])*(polar+polar.T))/(p[i]+p[j])
        assert np.linalg.norm(proj@proj-proj)<1e-12
        D+=proj/(k-1)
    M=.5*np.eye(k+1)+(np.eye(k+1)-D)/(2*(k+2))
    e,V=np.linalg.eigh(M)
    gap=e[-1]-e[-2]
    assert gap>=min(p)/(4*(k-1)*k*(k+2))
    assert abs(z@V[:,-1])>1-1e-10
    cut=k//2
    a=z.copy()
    a[cut:]=0
    b=z-a
    u=np.linalg.norm(a)*np.linalg.norm(b)
    a/=np.linalg.norm(a)
    b/=np.linalg.norm(b)
    T=int(np.ceil(12/gap))
    w=(a@V)*(b@V)
    # Geometric mean of phases for each pair of eigenvalues.
    x=e[:,None]-e[None,:]
    G=np.ones_like(x,dtype=complex)
    m=abs(x)>1e-12
    G[m]=np.expm1(1j*T*x[m])/(T*np.expm1(1j*x[m]))
    transfer=(w@G@w).real
    assert transfer>=max(0,u-np.pi/(T*gap))**2-1e-10
    print("sectors",k,"gap %.8f, mean transfer %.8f"%(gap,transfer))
