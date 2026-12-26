import numpy as np
from itertools import product
rng=np.random.default_rng(70962)

for d,L,m in [(2,4,2),(2,5,3),(3,4,3)]:
    W=list(product(range(L), repeat=d))
    U=sorted(product(range(1,L-1),repeat=d))
    def step(x,k,v):
        return x[:k]+(x[k]+v,)+x[k+1:]
    S=sorted(set(W)-{step(x,0,1) for x in U})
    N=len(W)
    B=len(S)
    assert B==N-(L-2)**d
    random_bonds={(x,k):rng.uniform(.8,1.2)*rng.choice([-1,1]) for x in W for k in range(d)}
    def extend(Q):
        spin=dict(zip(S,Q))
        for x in U:
            field=sum(random_bonds[x if s==1 else step(x,k,s),k]*spin[step(x,k,s)]
                      for k in range(d) for s in (-1,1) if (k,s)!=(0,1))
            v=spin[x]
            J=random_bonds[x,0]
            u=-(field-np.dot(v,field)*v)/J
            new=u+np.sqrt(1-np.dot(u,u))*v
            spin[step(x,0,1)]=new
            full=field+J*new
            assert np.linalg.norm(full-v*np.dot(full,v))<1.e-10
        out=np.array([spin[x] for x in W])
        assert np.max(abs(np.linalg.norm(out,axis=1)-1))<1.e-10
        return out
    z=rng.normal(size=(B,m-1))*.0005
    def chart(z):
        return np.column_stack((z,np.sqrt(1-np.sum(z*z,axis=1))))
    X=extend(chart(z))
    O=np.linalg.qr(rng.normal(size=(m,m)))[0]
    assert np.max(abs(extend(chart(z)@O)-X@O))<1.e-9
    def gram(Q):
        return (Q@Q.T)[np.triu_indices(len(Q),1)]
    # The rank test uses a generic chart point in the surface Gram coordinates.
    w=50*z
    jac=[]
    for i in range(w.size):
        u=np.zeros_like(w)
        u.flat[i]=1.e-6
        jac.append((gram(chart(w+u))-gram(chart(w-u)))/2.e-6)
    expected=(m-1)*B-m*(m-1)//2
    rank=np.linalg.matrix_rank(np.array(jac),tol=1.e-7)
    assert rank==expected
    print("d L m | surface sites, propagated sites, Gram chart rank",d,L,m,B,len(U),rank)
