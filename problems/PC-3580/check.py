"""Field and spectral-weight tests in SI. Energies supplied in meV."""
import numpy as np
from math import pi, sqrt, exp, tanh, sinh, cosh

e=1.602176634e-19
h=6.62607015e-34
hb=h/(2*pi)
meV=e/1000
k=1.380649e-23/meV
q=2*e
d=.59e-9
gap=20.
def K(x):
    if x<.01:
        return 1/3-7*x*x/90+31*x**4/2520
    if x>700:
        return 0.
    return (1/tanh(x)-1/x)/sinh(x)
def scale(B,v):
    return q*hb*B*v*v/(meV**2)
def kernel_grid(n):
    step=10/n
    z=step*(np.arange(n)+.5)
    return z*z,2*step*np.array([K(t*t) for t in z])
grids={n:kernel_grid(n) for n in (750,1500)}
def M(B,T,v,n=1500):
    b=scale(B,v)
    u,w=grids[n]
    x=gap**2*u/b
    s=np.exp(-x)
    if T>0:
        for j in range(1,1+int(50*k*T/gap)):
            s+=2*np.exp(-x-j*j*b/(4*(k*T)**2*u))
    return q*sqrt(b)*meV/(8*pi**1.5*hb*d)*(w@s)
def fit(count):
    lo,hi=1.e3,1.e6
    for i in range(70):
        mid=(lo+hi)/2
        if count*M(63,8,mid)>90:
            hi=mid
        else:
            lo=mid
    return (lo+hi)/2
for count in (1,4):
    v=fit(count)
    xi=hb*v/(gap*meV)*1.e9
    vals=[]
    for B,T in [(30,10),(35,8),(63,8),(63,80)]:
        mag=M(B,T,v)
        assert abs(mag-M(B,T,v,750))<2.e-6
        assert M(B,0,v)-1.e-6<=mag<=M(B,0,v)/tanh(gap/(2*k*T))+1.e-6
        vals.append(round(float(count*mag),5))
        if B==63 and T==8:
            b=scale(B,v)
            E0,E1=sqrt(gap**2+b),sqrt(gap**2+3*b)
            print("lowest transport lines (meV)",round(E1-E0,6),round(E1+E0,6))
    print("count,v(m/s),xi(nm),M30/10,M35/8,M63/8,M63/80",count,round(v,3),round(xi,5),vals)
    B=.1
    small=q*q*v*v/(24*pi*gap*meV*d)
    assert abs(M(B,0,v)/B/small-1)<1.e-4
g=sqrt(63/30)*tanh(gap/(20*k))
print("factor,required common offset (A/m/T),conservative second magnitude",round(g,7),round((200*g-90)/(63-30*g),5),round((200-32)*g,5))
print("35 to 63 T factor",sqrt(63/35)*tanh(gap/(16*k)))

# Drude energy integral with and without explicit differentiation.
def integral(T,n):
    t=k*T
    # integrate in units of temperature above gap
    dx=60/n
    x=dx*(np.arange(n)+.5)
    E=gap+t*x
    nb=1/np.expm1(E/t)
    I=t*dx*((1+(gap/E)**2)*nb).sum()
    J=dx*((E-gap**2/E)*nb*(1+nb)).sum()
    assert abs(I-J)<2.e-7*I
    return I
for T in (8,10,60,80,100,120,150):
    I=integral(T,150000)
    assert abs(I/integral(T,90000)-1)<1.e-7
    print("T(K),I(meV),sigma(tau=50 fs)/(e^2/h), tau for 0.1(e^2/h) in fs",
          T, '%.6g'%I,'%.6g'%(4*I*meV*50.e-15/hb),'%.6g'%(.1*hb*1.e15/(4*I*meV)))
    print("minimum at gap*tau/hbar >=1", '%.6g'%(4*I/gap))
