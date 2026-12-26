"""Finite checks of the dephasing, intensity and truncation identities."""
import numpy as np
from scipy.linalg import eigh, norm
from scipy.special import roots_genlaguerre
from scipy.stats import chi
from scipy.integrate import quad

rng=np.random.default_rng(15654)
def model(W,n):
    N=n*W
    i,j=np.triu_indices(N)
    b=(j//W-i//W)%n
    m=np.minimum(b,n-b)<=1
    i,j=i[m],j[m]
    d=len(i)
    assert d==N*(3*W+1)//2
    z=rng.normal(size=d)
    H=np.zeros((N,N))
    H[i,j]=H[j,i]=z/np.sqrt(3*W)
    return H,norm(z)/np.sqrt(d),d

for W,n in [(2,7),(3,9),(5,6)]:
    H,R,d=model(W,n)
    N=len(H)
    e,V=eigh(H/R)
    rows=V**2
    static=rows@rows.T
    assert np.max(abs(static.sum(1)-1))<1.e-12
    b=(np.arange(N)//W)*W
    for l in range(n):
        u=np.exp(2j*np.pi*l*b/N)
        a=u.conj()@static@u/N
        c=np.mean(abs(rows.T@u)**2)
        assert abs(a-c)<1.e-12
    t=.92
    # Average normalized radii directly and by spectral pairs independently.
    y,p=roots_genlaguerre(96,d/2-1)
    p=p/p.sum()
    r=np.sqrt(2*y/d)
    Z=V*V[0,:]
    packet=abs(np.exp(1j*t*r[:,None]*e)@Z.T)**2
    angle=(e[:,None]-e)*t
    kernel=np.einsum('i,ijk->jk',p,np.cos(r[:,None,None]*angle))
    corr=np.diag(Z@(kernel-np.eye(N))@Z.T)
    assert norm(p@packet-static[0]-corr)<1.e-12
    freq=angle[-1,0]
    a=quad(lambda x:chi.pdf(x,d)*np.cos(freq*x/np.sqrt(d)),0.,np.sqrt(d)+13)[0]
    assert abs(a-kernel[0,-1])<1.e-9
    print('W',W,'d',d,'radial pair and block identities passed')
    # Integrated radial second derivative, using the first two inverse moments.
    assert abs((d-1)**2*d/(d-2)-2*d*(d-1)+d*d-((d-1)*d/(d-2)+d))<1.e-8

W,n=3,27
H,_,_=model(W,n)
i=13*W
ix=np.arange(5*W,22*W)
J=np.eye(len(H))[:,ix]
B=J.T@H@J
V=H@J-J@B
a=np.eye(len(H))[:,i]
b=J.T@a
for k in range(9):
    assert norm(a-J@b)<1.e-12
    a,b=H@a,B@b
assert norm(a-J@b)>1.e-9
f,U=eigh(H)
g,Q=eigh(B)
initial=Q.T@J.T@np.eye(len(H))[:,i]
for t in [.8,5.,20.]:
    diff=U@(np.exp(1j*t*f)*(U.T@J@Q@initial))-J@Q@(np.exp(1j*t*g)*initial)
    delta=g[None,:]-f[:,None]
    integral=t*np.exp(.5j*t*delta)*np.sinc(.5*t*delta/np.pi)
    calc=1j*U@(np.exp(1j*t*f)*(((U.T@V@Q)*integral)@initial))
    assert norm(diff-calc)<1.e-12
    print('time',t,'seam error',format(norm(diff),'.4g'),'Duhamel matched')
