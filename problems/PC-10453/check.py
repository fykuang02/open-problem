"""A frozen-interface simulation. Distances in crystal radii."""
from fractions import Fraction as Fr
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

def quadratic(B, k):
    c = 1/(1/k+1-1/B)
    d = (1-1/B+k/2+(1-k)/(2*B))/((k-1)/B**3-(k+2))
    a = -1/(2*B)-d/B**3
    assert (1-k)*a - k/2 - (2+k)*d == 1-1/B
    assert a*B + Fr(1,2)+d/B**2 == 0
    return c*((B-1)/2+a*(B*B-1)/2+d*(1-1/B))/3

def frozen(B,k,p,n,hsteps):
    # Solve the modified Helmholtz Dirichlet-to-Neumann problem
    # for the transformed deficit, including the Robin coupling.
    ell=np.arange(n)
    lam=ell*(ell+1)
    a=p/2
    dr=(1-B)/hsteps
    # Radial function R_l times r, with an arbitrary outer slope.
    z=np.stack([np.zeros(n),-np.ones(n)])
    def fun(r,y):return np.stack([y[1],(a*a+lam/(r*r))*y[0]])
    for j in range(hsteps):
        r=B+j*dr
        f=dr*fun(r,z)
        g=dr*fun(r+dr/2,z+f/2)
        h=dr*fun(r+dr/2,z+g/2)
        l=dr*fun(r+dr,z+h)
        z+=(f+2*(g+h)+l)/6
    DN=1-z[1]/z[0]
    x,wt=leggauss(90)
    wt=wt/2
    P=legvander(x,n-1)*np.sqrt(2*ell+1)
    M=np.diag(DN+k)-a*(P.T@(P*(wt*x)[:,None]))
    b=np.linalg.solve(M,k*P.T@(wt*np.exp(a*x)))
    w=1-np.exp(-a*x)*(P@b)
    assert np.all((w>0)&(w<1))
    c=1/(1/k+1-1/B)
    # Illustrative diffusivity D proportional to (phi_g-phi)^2.6
    # up to phi_g; the uniform reservoir is on the plateau.
    phi_eq, phi_g, phi_inf, phi_crys=.494,.57,.60,.68
    phi=phi_g-(phi_g-phi_eq)*(1-w)**(1/3.6)
    assert phi.max()<phi_g<phi_inf
    speed=k*w/(phi_crys-phi)
    return np.array([k*wt@w/c, wt@speed, phi.min(),phi.max()])

for q in [Fr(6,5),Fr(2,1)]:
    coeff=quadratic(q,Fr(1))
    assert coeff==(Fr(-1,8505) if q<2 else Fr(1,216))
    print("B",q,"quadratic coefficient",coeff)
    for p in (0.,.01,.8):
        x=frozen(float(q),1.,p,12,400)
        y=frozen(float(q),1.,p,20,800)
        assert max(abs(x-y))<1e-9
        if not p:assert abs(y[0]-1)<1e-11
        if p==.01:assert abs((y[0]-1)/p**2/float(coeff)-1)<1e-4
        if p==.8:assert (y[0]-1)*float(coeff)>0
        print("P",p,"Q/Q0, mean speed, min and max surface phi",*[round(z,11) for z in y])
