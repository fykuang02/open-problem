"""Flat-interface diagnostic using only NumPy, no certified spectral enclosures."""
import numpy as np

def passive(q,dxmax):
    n=2*int(np.ceil(24/(q*dxmax)))
    dx=48/(q*n)
    x=(np.arange(n)-n//2)*dx
    z=np.exp(-np.abs(x)/np.sqrt(2))
    V=2*np.sqrt(3)*z/(1+z*z)
    a=(2*np.pi*np.fft.rfftfreq(n,dx))**2+q*q
    def multiplier(sig):
        h=1/(a+2+sig/a)
        def action(f):
            return V*np.fft.irfft(h*np.fft.rfft(V*f),n=n)
        f=V.copy()
        for j in range(46):
            f=action(f)
            f=f/np.sqrt(np.sum(f*f))
        return np.sum(f*action(f))
    lo,hi=-q**3,0
    assert multiplier(lo)>1>multiplier(hi)
    for it in range(33):
        mid=(lo+hi)/2
        if multiplier(mid)>1:
            lo=mid
        else:
            hi=mid
    return (mid/q**3+np.sqrt(2)/3)/q

print('q   estimated fourth coefficients at two mesh sizes')
for q in (.16,.08,.04,.02,.01):
    a=passive(q,.32)
    b=passive(q,.25)
    print('%.3g %.5f %.5f'%(q,a,b))
    assert abs(a-b)<.0002
assert abs(b+11/18)<.02
print('predicted limit %.6f'%(-11/18))
