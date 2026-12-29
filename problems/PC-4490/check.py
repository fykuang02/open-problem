import numpy as np
from itertools import combinations_with_replacement
from math import sqrt
from fractions import Fraction as F

# Uniform lower curvature in the leading coefficient.
Amax=F(1,8)
Bmax=F(1,4)+F(1,8)*(F(1,8)+F(1,8))
Cmin=(1-Amax-Bmax)/2
assert min(Cmin-Amax,Cmin-Bmax)==F(1,64)
print('leading curvature at least',F(1,64))

L=6
grid=[np.array([i,j])*2*np.pi/L for i in range(L) for j in range(L)
      if (i,j) not in ((0,0),(L//2,L//2))]
m=len(grid)
def gamma(p):
    return np.cos(p).mean()
s=np.array([sqrt(1-gamma(k)**2) for k in grid])
def V(p,i):
    return sqrt((1+s[i])/(2*s[i]))*(gamma(p+grid[i])-gamma(grid[i])*gamma(p)/(1+s[i]))
def coefficients(p):
    v=np.array([V(p,i) for i in range(m)])
    a=np.sum(v*v/s)/L**2
    b=a*np.sum((v/s)**2)/L**2
    for i,k in enumerate(grid):
        for j,l in enumerate(grid):
            W=v[i]*V(p+k,j)/s[i]+v[j]*V(p+l,i)/s[j]
            b-=W*W/(s[i]+s[j])/(2*L**4)
    return np.array([-a,b])
def rayleigh(p):
    # Occupation-state construction, no continuum symmetrization factors.
    pairs=list(combinations_with_replacement(range(m),2))
    d=np.array([0]+list(s)+[s[i]+s[j] for i,j in pairs])
    W=np.zeros((len(d),len(d)))
    for i,k in enumerate(grid):
        W[0,1+i]=V(p,i)/L
        for j in range(m):
            c=1+m+pairs.index(tuple(sorted((i,j))))
            W[1+i,c]=sqrt(1+(i==j))*V(p+k,j)/L
    W+=W.T
    u0=np.eye(len(d))[0]
    vec=[u0]
    energy=[0]
    for l in range(1,5):
        source=W@vec[-1]
        energy.append(source[0])
        y=sum(energy[j]*vec[l-j] for j in range(1,l+1))-source
        vec.append(np.r_[0,y[1:]/d[1:]])
    return np.array([energy[2],energy[4]])
Q=np.array([np.pi,np.pi])
for p in [np.array([0.,0.]),np.array([.3,1.7]),Q/2,np.array([0.,np.pi])]:
    c=coefficients(p)
    np.testing.assert_allclose(c,rayleigh(p),atol=1e-12,rtol=0)
    np.testing.assert_allclose(c,coefficients(Q-p),atol=1e-12,rtol=0)
    print('quadratic, quartic:',*(format(float(x),'.9f') for x in c))
print('occupation-space and ordered-integral expressions agree at four test momenta')
