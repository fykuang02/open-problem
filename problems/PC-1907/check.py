import numpy as np
from scipy.integrate import solve_ivp, quad
G=1.3
drag=1.7
D=G/drag
lam=0.7
r=0.9
L=np.array([[0.,r],[0.,0.]])
B=np.array([[1+2*(r/lam)**2,r/lam],[r/lam,1.]])
s0=np.array([[0.,-G],[-G,0.]])
for x,y in [(1.,0.),(0.9,0.55),(1.3,-0.4),(0.,1.)]:
    def mode(t):
        k=np.array([x,y-r*x*t])
        n=k/np.linalg.norm(k)
        return k,n,np.array([-n[1],n[0]])
    def rhs(t,u):
        S=u.reshape(2,2)
        k,n,m=mode(t)
        iv=-m*(m@S@k)/drag
        return (L@S+S@L.T-lam*S+G*(np.outer(iv,k@B)+np.outer(B@k,iv))).ravel()
    k,n,m=mode(0)
    z0=m@s0@n
    g0=k@s0@k
    def A(t):
        return D*((k@B@k)*t-r*x*(B@k)[1]*t*t+(r*x)**2*t**3/3)
    def f(s):
        return r*(x*x-(y-r*x*s)**2)/(x*x+(y-r*x*s)**2)**2
    def Z(t):
        # integrate in a rescaled time coordinate near the endpoint
        v=mode(t)[0]
        scale=D*(v@B@v)
        return z0*np.exp(-A(t))+g0*quad(lambda u:np.exp(A(t-u/scale)-A(t))*f(t-u/scale)/scale,0,min(500,t*scale),epsabs=1e-21)[0]
    sol=solve_ivp(rhs,(0,3),s0.ravel(),rtol=2e-12,atol=1e-14,dense_output=True)
    for t in (0.1,0.47,1.8,3.0):
        _,n1,m1=mode(t)
        assert abs(m1@sol.sol(t).reshape(2,2)@n1-Z(t)*np.exp(-lam*t))<1e-10
    if x*y:
        a=80
        ratio=Z(a)*a**4/(-g0/(D*r**3*x**4))
        assert abs(ratio-1)<0.13
        print('oblique asymptotic ratio at t=80',format(ratio,'.4f'))
print('full tensor and scalar quadrature agree at 16 points')
