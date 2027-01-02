"""Guard margins, stripe manifold, and determinant winding checks."""
import numpy as np
from math import pi,cos
from fractions import Fraction as Q
from itertools import product

q=16
def c(x,P=16):return 1-cos(2*pi*x/P)
bounds=[.042-2*c(.5,15.99),c(.8,16.01)-.042,c(.8)-c(.2)-.042,c(1.2)-c(.5)-.042]
assert min(bounds)>.003
assert min(c(.8,16.01)-c(.2,15.99),c(1.2,16.01)-c(.8,15.99))>.02
print('chemical margins',*(round(x,7) for x in bounds))
for d in range(8):
    lo=d*15.99-2.6
    hi=d*16.01+2.6
    for k in [-1,0,1]:
        if d==k:assert lo>=k*q-4 and hi<=k*q+4
        else:assert lo>k*q+4 or hi<k*q-4
for m,n in product(range(9),repeat=2):
    assert max(m+n-1,0)<=m*n+m*(m-1)//2+n*(n-1)//2

# Enumerate the surviving x-alternating strings on a 4 x 3 x 3 cell torus.
# Check both diagonal generators and the mismatch counts.
survive=0
for bits in product([0,1],repeat=9):
    f=lambda x,y,z:(bits[3*(y%3)+z%3]+x)%2
    hits=0
    for e in [(0,0),(0,1),(1,0)]:
        totals=[f(x,y,z)+f(x+1,y+e[0],z+e[1]) for x,y,z in product(range(4),range(3),range(3))]
        assert totals.count(0)==totals.count(2)
        hits+=totals.count(2)
    survive+=int(hits==0)
assert survive==2
print('stripe vacua',survive)

# Discretized Chern number of the original q-site single-particle Harper
# problem with a seam twist and a positive phase cycle.  The finite grid
# is a sign and normalization check, not a gap proof.
def band(nx,npump):
    z=np.zeros((nx,npump,q),complex)
    t=.019
    for k in range(nx):
        h=-t*np.eye(q,k=-1,dtype=complex)
        h[0,-1]=-t*np.exp(2j*pi*k/nx)
        h=h+h.conj().T
        for j in range(npump):
            u=1-np.cos(2*pi*(np.arange(q)/q-j/npump))
            z[k,j]=np.linalg.eigh(h+np.diag(u))[1][:,0]
    def link(axis):
        ov=(z.conj()*np.roll(z,-1,axis=axis)).sum(axis=2)
        assert np.min(abs(ov))>.5
        return ov/abs(ov)
    a=link(1)
    b=link(0)
    curl=a*np.roll(b,-1,axis=1)*np.conj(b*np.roll(a,-1,axis=0))
    return np.angle(curl).sum()/(2*pi)
for n in [128,256]:
    v=band(17,n)
    print('one filled x band, grid',17,n,'winding',round(v,9))
    assert abs(v-1)<1e-8

# Trace both stripe branches of the disconnected pump, including odd
# transverse well counts. x translations exchange them.
def Qx(my,mz):
    mx=4
    routes=[sum(j+1==mx for j in range(p,mx,2))for p in (0,1)]
    assert routes==[0,1]
    return Q(sum(routes)*my*mz,2)
my,mz=1601,1603
assert my*q/(my+1)>15.99 and mz*q/(mz+1)>15.99
u,v,w,x=[Qx(my+i,mz+j) for i,j in product((0,1),repeat=2)]
assert x-v-w+u==Q(1,2)
print('mixed flux difference',x-v-w+u,'drift',4*q*u/(2*my*mz))
