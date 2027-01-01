"""Discrete spectral identities and synthetic finite-size controls. No data needed."""
import numpy as np

def lengths(c,offset):
    n=len(c)
    v=n*n
    q=2*np.pi/n
    x=np.arange(n)
    x=np.minimum(x,n-x)
    r2=x[:,None]**2+x[None,:]**2
    chord=(2*np.sin(q*x/2)/q)**2
    d2=chord[:,None]+chord[None,:]
    s=np.fft.fft2(c+offset/v).real
    assert np.min(s)>-1e-7
    def energy(t):
        return sum(np.sum((np.roll(t,1,j)-t)**2) for j in (0,1))/(v*q*q)
    a=(s[0,1]+s[0,-1]+s[1,0]+s[-1,0])/4
    z=s.copy()
    z[0,0]=a
    p=np.fft.ifft2(z).real
    d=energy(z)
    e=energy(s)
    b=np.sum(p*p)
    assert np.isclose(e-d,4*(s[0,0]-a)**2/(v*q*q),atol=1e-9)
    assert np.isclose(np.sum(z*z)/v,b)
    assert np.isclose(d,np.sum(d2*p*p))
    assert (4/np.pi**2)*np.sum(r2*p*p)-1e-10<=d<=np.sum(r2*p*p)+1e-10
    return (d/b)**.5,e

for n in (32,64,128,256):
    c=np.zeros((n,n))
    c[0,0]=1
    length,raw=lengths(c,9.)
    assert length<1e-10 and abs(raw-81/np.pi**2)<1e-9
    c[0,1]=c[0,-1]=-.25
    length,_=lengths(c,0.)
    assert abs(length-1/3)<2/n**2
    assert abs(lengths(c,50.)[0]-length)<1e-10
    print("n, signed range, contamination energy",n,round(length,7),round(raw,7))

n=256
x=np.arange(n)
for width in (2,4,8,16):
    a=sum(np.exp(-((x+k*n)/width)**2/2) for k in (-1,0,1))
    c=a[:,None]*a[None,:]
    length,_=lengths(c,20.)
    assert abs(length/width-1)<.04
    print("width, corrected range",width,round(length,5))

# Recover the true finite-square minimum from differences under arbitrary
# uniform offsets. Also compare the annulus and spectral conventions.
for R in (2,3,5,7):
    x = np.arange(-2*R**2, 2*R**2+1)
    grid = np.maximum(abs(x[:,None]),abs(x[None,:]))
    B, A = grid <= R, grid >= R**2
    d2 = x[:,None]**2 + x[None,:]**2
    g = (d2==0).astype(float)-.25*((d2==1)&(x[:,None]==0))
    for off in (-12.75,0.,42.):
        z = g + off
        f = (z[B]-z[A].mean())**2
        assert abs(np.sqrt((f*d2[B]).sum()/f.sum())-1/3) < 1e-11
        for s in (.3, .4):
            w = d2[B]-s*s
            d = z[B]-z.max()
            a = -np.dot(w,d)/w.sum()
            v = np.dot(w,(d+a)**2)
            assert (v>0) == (s<1/3)
            assert abs(v-(np.dot(w,d*d)-np.dot(w,d)**2/w.sum())) < 1e-10
print("annulus and strict witnesses passed at 4 radii and 3 offsets")
