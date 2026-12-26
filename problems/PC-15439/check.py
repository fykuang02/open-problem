"""Finite-volume identities and independent optimization checks for PC-15439."""
from itertools import combinations
import numpy as np
from scipy.linalg import expm

def segment(n,k,p):
    q=1-p
    a=.5*np.log(p/q)
    D=np.sqrt(p*q)
    m=n-k
    eta=np.array([np.isin(np.arange(n),o) for o in combinations(range(n),k)],int)
    x=np.arange(n+1)
    height=2*np.pad(eta.cumsum(axis=1),((0,0),(1,0)))-x
    Z=np.exp(a*height)
    B=np.exp(a*(abs(x-m)-m))
    W=np.exp(-a*m)
    A=(Z/(a*W)).sum(axis=1)
    h=len(Z)
    L=np.zeros((h,h))
    rates=[]
    inverse={tuple(o):i for i,o in enumerate(eta)}
    for i,o in enumerate(eta):
        ri={}
        for j in range(n-1):
            if o[j]==o[j+1]: continue
            u=o.copy()
            u[j:j+2]=u[j:j+2][::-1]
            f=inverse[tuple(u)]
            rr=p if o[j] else q
            ri[(j+1,height[i,j+1],o[j])]=f
            L[i,f]=rr
            L[i,i]-=rr
            # check the one-sided activity identity near each moving particle
            for b in [j,j+1]:
                delta=Z[i,b+1]**2-np.exp(-2*a)*Z[i,b]**2
                assert abs(delta-o[b]*2*np.sinh(2*a)*Z[i,b]**2)<1e-10
        rates.append(ri)
    pi=np.exp(2*a*(eta@x[1:]))
    pi/=sum(pi)
    assert abs(pi@L).max()<1e-12
    H=pi@Z
    assert min(H-B)>-1e-11 and max(H-B-W**2/B)<1e-11
    assert abs((L@Z)[:,1:-1]-D*(Z[:,2:]+Z[:,:-2])+Z[:,1:-1]).max()<1e-10
    R=D*np.eye(n-1,k=1)
    K=R+R.T-np.eye(n-1)
    for s in [.4,2.,8.]:
        assert abs((expm(s*L)@Z-H)[:,1:-1]-(Z-H)[:,1:-1]@expm(s*K)).max()<1e-9
    pairs=0
    for top in range(h):
        for low in range(top+1,h):
            if np.any(height[top]<height[low]): continue
            pairs+=1
            gap=A[top]-A[low]
            drift=quad=0.
            for key in rates[top].keys()|rates[low].keys():
                f=rates[top].get(key,top)
                g=rates[low].get(key,low)
                assert np.all(height[f]>=height[g])
                jump=A[f]-A[g]-gap
                rr=p if key[2] else q
                drift+=rr*jump
                quad+=rr*jump*jump
                assert abs(jump)<8*gap
            assert drift<1e-9
            active=height[top,1:-1]!=height[low,1:-1]
            for i in [top,low]:
                corners=active&(eta[i,:-1]!=eta[i,1:])
                assert quad>=min(p,q)*np.sum((B[1:-1][corners]/W)**2)-1e-10
    print('segment',n,'particles',k,'p',p,'ordered unequal pairs',pairs)

for args in [(5,1,.58),(6,2,.53),(8,4,.68),(9,4,.56)]:
    segment(*args)
for c,rho in [(.3,.25),(1.,.25),(2.,.125),(7.,.25),(8.,.5)]:
    d=max(0.,1-2*rho-.5/c)
    t=(c+.5+np.sqrt((c+.5)**2-c*c*d*d))/(c*c)
    r=np.linspace(max(0,1-rho-.5/c),min(1,1-rho+.5/c),100001)
    inside=c*abs(r-(1-rho))<=.5+1e-10
    def score(s):
        return np.max(c+.5-c*c*s/2-(r[inside]-rho)**2/(2*s))
    assert abs(score(t))<1e-5 and score(t*.99)>0>score(t*1.01)
    print('c %.3f rho %.3f distance %.6f cutoff %.8f'%(c,rho,d,t))
