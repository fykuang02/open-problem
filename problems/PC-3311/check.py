"""Check the two fiber forms by independent exchange enumeration on compact vectors."""
import numpy as np
from itertools import product
rng=np.random.default_rng(3311)
def check(s,p,M):
    z=np.exp(1j*p)
    G=list(product(range(M+1),repeat=s-1))
    u=rng.normal(size=len(G))+1j*rng.normal(size=len(G))
    u=u/np.linalg.norm(u)
    psi=dict(zip(G,u))
    def amp(S):
        S=sorted(S)
        return z**S[0]*psi.get(tuple(np.diff(S)-1),0.)
    def expect(r):
        ans=0j
        for g,u in psi.items():
            S=set(np.cumsum([0]+[1+d for d in g]))
            for site in S:
                for j in (site-r,site+r):
                    if j not in S:
                        ans+=u.conjugate()*(u-amp(S.difference({site})|{j}))/2
        return ans
    def T(i,x):
        if i==0:return z*x
        if i==s:return x
        b=np.roll(x,-1,axis=i-1)
        idx=[slice(None)]*(s-1);idx[i-1]=-1;b[tuple(idx)]=0
        return b
    phi=np.array(list(psi.values())).reshape((M+1,)*(s-1))
    def D(i,x):return T(i-1,x)-T(i,x)
    n2=lambda x:np.vdot(x,x).real
    E=sum(n2(D(i,phi)) for i in range(1,s+1))/2
    W=sum(n2(D(i,D(i,phi))) for i in range(1,s+1))/2
    for i in range(1,s):
        edge=D(i,phi)-D(i+1,phi)
        W+=n2(np.take(edge,0,axis=i-1))/2
    d=(z-1)/s
    Q=sum(n2(D(i,phi)-d*phi) for i in range(1,s+1))/2
    a,b=expect(1),expect(2)
    return max(abs(a-E),abs(4*a-b-W),abs(E-Q-s*abs(d)**2/2))
for s in range(2,7):
    err=max(check(s,p,3) for p in (0.2,1.3,np.pi,-2.))
    print('s',s,'max residual %.3e'%err)
    assert err<3.e-12
print('PASS. These tests check form identities on finite support, not the infinite-volume gap.')
