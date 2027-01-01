"""Quadrature check of the determinant and integrated minimum."""
import numpy as np
from numpy.polynomial.hermite import hermgauss
z,w = hermgauss(10)
w = w/np.sqrt(np.pi)
h,alpha,beta = .16,1.,3.
a,b = 1-h*beta,1-h*alpha
grid = np.array([-4.,-2.,-.25,0.,.2,.9,2.,5.])
def data(k):
    y = grid[:,None]
    jac = np.ones_like(y)
    mass = np.ones(1)
    for _ in range(k):
        # V(t)=t^2+sin(t)
        jac = np.repeat(jac*(1-h*(2-np.sin(y))), len(z),axis=1)
        y = ((y-h*(2*y+np.cos(y)))[:,:,None]+2*np.sqrt(h)*z).reshape(len(grid),-1)
        mass = np.outer(mass,w).ravel()
    return y@mass,(y*y)@mass,jac@mass,2*(jac*y)@mass
for k in range(6):
    g,f,d,e = data(k)
    i,j = np.triu_indices(len(grid),1)
    ratio = (d[i]*e[j]-e[i]*d[j])/(2*a**(3*k)*(grid[j]-grid[i]))
    p,q = np.r_[i,j],np.r_[j,i]
    integ = (f[q]-f[p]-e[p]/d[p]*(g[q]-g[p]))/((a**3/b)**k*(grid[q]-grid[p])**2)
    assert min(ratio.min(),integ.min())>1-1e-10
    print(k, "min ratios, determinant and minimum", round(ratio.min(),6),round(integ.min(),6))
