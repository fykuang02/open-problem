"""Independent direct Fock construction of each vector after removing a singlet."""
from joint import *
from itertools import product,combinations
def check(nodal):
    L=3;V=L**2
    rng=np.random.default_rng(2810)
    F=rng.normal(size=(V,V)) if not nodal else rng.integers(-2,3,size=(V,V)).astype(float)
    if nodal:F[0]=F[3]
    m=jastrow(L,2,F,1.2,-.24,[.13,-.17],[.16,.093])
    m.h+=rng.normal(size=m.h.shape)*.13
    inds=list(combinations(range(V),2))
    pos=[np.array(k) for k in product(inds,repeat=2)]
    def psi(p):
        (i,k),(j,l)=p
        return (F[i,j]*F[k,l]-F[i,l]*F[k,j])*exp(m.log_j(occup(V,p)))
    w=np.array([psi(p) for p in pos])
    w/=np.linalg.norm(w)
    result=np.zeros((V,V*V));actual=np.zeros((3,8))
    def obs(u,v):
        a=lambda i:np.exp(2j*np.pi*(i%3)/3)
        z=(sum(map(a,u))-sum(map(a,v)))/(2*V)
        c=sum(a(i)**2 for i in [*u,*v])/V
        h=z*z*np.conj(c)
        s=abs(z)>.065
        b=s and abs(c)>.095
        return np.array([1,abs(z)**2,abs(c)**2,h.real,s,b,b and h.real>abs(h.imag),b and -h.real>abs(h.imag)])
    ordinary=np.zeros(8)
    for (u,v),val in zip(pos,w):
        if val==0:continue
        vec=evaluate(Chain(m,None,np.array([u,v])),.065,.095)
        actual+=val**2*np.stack(vec[:3])
        ordinary+=val**2*obs(u,v)
        for a,i in enumerate(u):
            for b,k in enumerate(v):
                # In the sorted basis remove the down particle before the up particle.
                r=u[1-a]*V+v[1-b]
                for d in range(4):
                    if k!=m.nn[i,d]:continue
                    for x in (i,k):
                        result[x,r]+=(-1)**(a+b+d//2)*val/(4*sqrt(2))
    maskrows=np.array([obs([i],[j]) for i in range(V) for j in range(V)])
    gram=np.einsum('ia,ja,ab->ijb',result,result,maskrows)
    far=np.array([[(i//3!=j//3 and i%3!=j%3) for j in range(V)] for i in range(V)])
    reference=np.stack([ordinary,gram.mean((0,1)),gram[far].mean(0)])
    err=np.max(abs(reference-actual),axis=1)
    # Test indicator columns that can otherwise vanish on a two-particle remainder.
    if not err.max()<2.e-12 or not reference[1,5]>0:raise ArithmeticError((err,reference))
    print(len(pos),'configurations',sum(w==0),'nodes','max errors',err,flush=True)
if __name__=='__main__':
    check(False);check(True)
