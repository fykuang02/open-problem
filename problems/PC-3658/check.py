"""Finite identities and asymptotic diagnostics. Requires numpy and mpmath."""
import itertools, math
import numpy as np
from mpmath import barnesg

def charge(x):
    return np.array(x, float) - .5

J=np.array([[0,1],[-1,0]])
def twist(x):
    z=charge(x)
    return sum(z[i]@J@z[j] for i in range(len(z)) for j in range(i+1,len(z),2))/2

def identities():
    t=.62
    gate=np.zeros((4,4,4,4),complex)
    basis=list(itertools.product(range(2),repeat=2))
    for i,a in enumerate(basis):
        for j,b in enumerate(basis):
            gate[j,i,i,j]=np.exp(-1j*t*charge(a)@J@charge(b))
    for axes in [(0,1,2,3),(0,2,1,3)]:
        g=gate.transpose(*axes).reshape(16,16)
        assert np.allclose(g@g.conj().T, np.eye(16))
    for w in itertools.product(basis, repeat=6):
        sw=[w[i^1] for i in range(6)]
        z=charge(w)
        assert twist(sw)-twist(w)==-sum(z[i]@J@z[i+1] for i in range(0,6,2))
        if not (w[2][0] or w[3][1]):
            v=list(w)
            v[2]=(1,w[2][1])
            v[3]=(w[3][0],1)
            a,b=z[::2,0],z[1::2,1]
            assert twist(w)-twist(v)==-a[0]+b[0]+(sum(a)-sum(b))/2
    print('gate and twist checks passed, 4096 six-site inputs')

def corr(r,theta):
    d=np.arange(r)[:,None]-np.arange(r)[None,:]+1
    f=1+np.exp(1j*theta)
    return np.exp(-.5j*r*theta)*np.linalg.det(.5*f*np.sinc(d/2)-(d==0))/f

def leading(r,y):
    b,c=(y-1)/2,(-1-y)/2
    amp=2**(2*b*c)/(2*math.cos(math.pi*y/2))
    amp*=float(barnesg(1+b)*barnesg(1-b)*barnesg(1+c)*barnesg(1-c))
    return amp*np.exp(-.5j*math.pi*y)*r**(-b*b-c*c)

if __name__=='__main__':
    identities()
    ys=[1-math.sqrt(x) for x in (1.5,2.5)]
    D=sum(.5*(1+y*y) for y in ys)
    assert abs(D-sum(ys)-2)<1e-14
    print('block Delta = %.10f'%D)
    for r in (8,31,64,127):
        ratios=[corr(r,np.pi*y)/leading(r,y) for y in ys]
        assert max(abs(z.imag) for z in ratios)<1e-10
        print('r=%d   exact/FH:'%r,*(round(z.real,8) for z in ratios))
    assert max(abs(z-1) for z in ratios)<.03
