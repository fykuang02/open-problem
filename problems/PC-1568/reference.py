"""Independent numerical continuum check only. Not used to certify either bound."""
import numpy as np

def split(n,steps):
    x=2*np.pi*np.arange(n)/n
    v=(.75+.125*np.cos(x)).astype(complex)
    dt=.25/steps
    k=np.fft.fftfreq(n)*n
    half=np.exp(-.5j*k*k*dt)
    for _ in range(steps):
        v=np.fft.ifft(half*np.fft.fft(v))
        v*=np.exp(2j*dt*abs(v)**2)
        v=np.fft.ifft(half*np.fft.fft(v))
    intensity=abs(v)**2
    assert abs(intensity.mean()-73/128)<1e-10
    return np.mean(intensity**2)/(73/128)**2

for n in (64,128):
    last=None
    for m in (128,256,512,1024):
        y=split(n,m)
        print("modes %3d steps %4d kurtosis %.10f"%(n,m,y))
        if last is not None:
            extrap=(4*y-last)/3
        last=y
    assert abs(extrap-1.058851187461266)<2e-11
    print("two-finest Richardson %.10f"%extrap)
