"""Check the finite free-segment bounds, tilt identity and marginal scale."""
from itertools import product
import numpy as np
from scipy.linalg import polar

a=0.55
def data(s):
    prob=1/(1+np.exp(2*a*s))
    def K(p):
        return np.log(prob*np.exp(p*a)+(1-prob)*np.exp(-p*a))
    def tilt(p):
        return prob*np.exp(p*a-K(p))
    return prob,K,tilt

def segment(z):
    P=np.r_[0.,z.cumsum()]
    F2=np.triu(np.exp(2*(P[None,:]-P[:,None]))).sum()
    M=np.eye(len(P))-np.diag(np.exp(z),-1)
    U=polar(M)[0]
    C=abs(np.linalg.det(U[1:,:-1]))
    assert abs(C-abs(U[0,-1]))<1e-11
    ratio=C*np.sqrt(F2)*np.exp(-P[-1])
    assert 1/np.sqrt(np.pi)-1e-10<=ratio<=1+1e-10
    return F2,P[-1],ratio

r=9
obs=np.array([segment(a*np.array(z)) for z in product([-1,1],repeat=r)])
print("free-segment ratio range",round(obs[:,2].min(),7),round(obs[:,2].max(),7))
for s in (0.65,1.35):
    prob,K,tilt=data(s)
    m=np.rint((r+obs[:,1]/a)/2)
    law=lambda w:w**m*(1-w)**(r-m)
    for p in (s-1.,s-0.6,s-1.6):
        left=law(prob)@(np.exp(p*obs[:,1])*obs[:,0]**(-p/2))
        right=np.exp(r*K(p))*(law(tilt(p))@obs[:,0]**(-p/2))
        assert abs(left/right-1)<1e-11
    assert abs(K(s+1)-K(s-1))<1e-12
print("tilt identities for both signs passed")
# A marginal-tilt finite-scale diagnostic, not an asymptotic proof
rng=np.random.default_rng(90807)
R=np.ones(4096); W=R.copy()
q=data(1.35)[2](0.35)
for j in range(1,4097):
    R=1+R*np.where(rng.random(len(R))<q,np.exp(2*a),np.exp(-2*a))
    W+=R
    if j in (64,256,1024,4096):
        med=np.median(W)/j
        print("r",j,"median W/r",round(med,4),"median W/(r log r)",round(med/np.log(j),4))
