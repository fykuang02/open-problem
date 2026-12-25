"""Periodic slopes and direct real-line frequency quadrature using NumPy."""
import numpy as np
def energy(f):
    n=len(f)
    return np.sum(abs(np.fft.fftfreq(n)*n)*abs(np.fft.fft(f)/n)**2)
t=.72
J=np.log((1+t)/(1-t))
x=np.arange(2**15)*(2*np.pi/2**15)
for m in (1,3):
    h=np.cos(x)**m
    scores=[energy(np.log1p(t*np.tanh(beta*h/2))) for beta in (80,320,1280)]
    slope=(scores[-1]-scores[-2])/np.log(4)
    warm=(scores[1]-scores[0])/np.log(4)
    theory=J**2/(np.pi**2*m)
    print("order",m,"slopes %.7f %.7f predicted %.7f"%(warm,slope,theory))
    assert abs(slope-theory)<abs(warm-theory)
    assert abs(slope/theory-1)<.04
for m in (2,4):
    h=(1-np.cos(x))**(m//2)
    # Fourier integral for the line profile. Truncate the exponentially small tails.
    u=np.linspace(-10,10,1200,endpoint=False)
    k=np.arange(.005,60,.01)
    F=np.log1p(-t*np.tanh(u**m/2))-np.log1p(-t)
    integ=np.concatenate([np.cos(np.outer(z,u))@F*(u[1]-u[0]) for z in np.array_split(k,40)])
    real=2*.01*np.sum(k*integ**2)/(4*np.pi**2)
    values=[energy(np.log1p(-t*np.tanh(beta*h/2))) for beta in (400,40000)]
    print("order",m,"circle %.7f %.7f, line %.7f"%(*values,real))
    assert abs(values[1]-real)<abs(values[0]-real) and abs(values[1]-real)<.003
