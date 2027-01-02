"""Independent angular quadrature and peak checks."""
import numpy as np
x=np.arange(2048)*2*np.pi/2048
e=np.column_stack([np.cos(x),np.sin(x),0*x])
t=np.column_stack([-np.sin(x),np.cos(x),0*x])
for c in (-1,-.5,0,.3,1):
    s=np.sqrt(1-c*c)
    a=np.array([1.,0,0])
    b=np.array([0.,c,s])
    A=(1+c)**2/4; B=(1-c)**2/4
    for d in (0.,.4,np.pi/2):
        n=np.outer(np.cos((x-d)/2),a)+np.outer(np.sin((x-d)/2),b)
        Me=2*np.sum(e*n,axis=1)[:,None]*n-e@(np.outer(a,a)+np.outer(b,b))
        T=np.sum(Me*t,axis=1); Z=Me[:,2]
        C=(A*A+B*B)/2 + s*s/4*((1-c)**2/2+(1+c)**2*np.sin(d)**2)
        assert abs(np.mean(T*T+Z*Z)-C)<1e-13
        y=x+d; z=3*x-d
        assert np.max(np.abs(T+A*np.sin(y)+B*np.sin(z)))<1e-13
        f=-A/3*np.sin(y)-B/15*np.sin(z)
        df=-A/3*np.cos(y)-B/5*np.cos(z)
        ddf=A/3*np.sin(y)+3*B/5*np.sin(z)
        inv=np.mean(2*f*(2*f+ddf)-df**2)
        assert abs(inv-A*A/18+23*B*B/450)<1.e-13
        print("c, phase, invariant, spectral weight",*[round(v,8) for v in [c,d,inv,C]])
q=(23/25)**.25
print("zero", (q-1)/(q+1))
k=np.linspace(.00001,4,50000)
assert abs(k[np.argmax(k/(1+k**2)**3)]-1/np.sqrt(5))<5.e-5
