import numpy as np
from scipy.linalg import expm, expm_frechet
m=22
k=np.arange(-m,m+1)
X=(np.diag(np.ones(2*m),1)+np.diag(np.ones(2*m),-1))/2
for b in (0,.1,1,10):
    for u in (1,3):
        G=-b*np.diag(k*k)+u*X
        P,K=expm_frechet(G,X)
        z=P[m,m]
        coeff=u*(2*(X@P)[m,m]-K[m,m])/z
        assert coeff>0
        print("b=%g U=%g coefficient %.9f"%(b,u,coeff))
theta=np.arange(2048)*2*np.pi/2048
for a in (.1,1.,100.):
    assert abs(np.mean(1/(1+a*(1-np.cos(theta))))-1/np.sqrt(1+2*a))<1e-12
print("three reciprocal-speed averages checked")
