"""Finite tests of the two transfers used in the proof."""
import numpy as np
rng=np.random.default_rng(15657)
W,L=2,5
b=W**2
coords=np.repeat(np.array(list(np.ndindex(L,L))),b,axis=0)
d=abs(coords[:,None,:]-coords[None,:,:])
mask=np.minimum(d,L-d).sum(axis=2)<=1
N=len(coords)
g=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))
H=mask*(g+g.conj().T)/(2*np.sqrt(5*b))
eta=.08
minor=H[1:,1:]
h=H[1:,0]
z=.15+1j*eta
u=np.linalg.solve(minor-z*np.eye(N-1),h)
c=eta+np.vdot(h,u).imag
for a in [-2.,-.01,.3,4.]:
    H[0,0]=a
    lam,V=np.linalg.eigh(H)
    val=np.sum(abs(V[0,:])**2/(lam-z))
    assert abs((-1/val).imag-c)<1.e-10
    assert val.imag<=1/c+1.e-10
    mass=abs(V[0,abs(lam-z.real)<=eta])**2
    assert mass.sum()<=2*eta/c+1.e-10
print("four diagonal changes, Schur and projector inequalities passed")

# Cut the wrap bonds of an actual torus. Test the residual of the local column.
D=H.copy()
D[(d.max(axis=2)==L-1)]=0.
origin=b*((L//2)*L+L//2)
v=np.eye(N)[:,origin]
r=np.linalg.solve(H-z*np.eye(N),v)
s=np.linalg.solve(D-z*np.eye(N),v)
res=np.linalg.norm((H-D)@s)
assert abs((r-s)[origin])<=res/eta
print(f"diagonal resolvent difference={abs((r-s)[origin]):.6f}, residual bound={res/eta:.6f}")
