import numpy as np
from scipy.optimize import least_squares,minimize_scalar
k=np.pi/6
d=.18
n=1.0001
a=(n+1/n)/2
b=(n-1/n)/2
def R(s,k=k):return np.diag(np.exp([1j*k*s,-1j*k*s]))
def slab(s,k=k):
    t=k*n*s
    u=np.cos(t)+1j*a*np.sin(t);v=1j*b*np.sin(t)
    return np.array([[u,v],[v.conjugate(),u.conjugate()]])
def product(x,j,s,k=k):
    H=np.eye(2,dtype=complex)
    for h in range(j+1):
        if h:H=R(x[h]-x[h-1]-d,k)@H
        H=slab(s if h==j else d,k)@H
    return H
def coords(x):
    m1,m2=[np.exp(-2j*np.pi*h*x/12).sum() for h in (1,2)]
    prefix=np.sin(k*d)*np.exp(-1j*k*d)*np.exp(-2j*k*x[:6]).sum()
    return np.array([m1,m2,prefix]).view(float)
x0=np.arange(12,dtype=float)
v=np.exp(-2j*k*(5+d));w=np.exp(-2j*k*6)
target=np.zeros(6);target[4:]=[.012*(v-w).real,.012*(v-w).imag]
J=np.array([(coords(x0+e*1e-6)-coords(x0-e*1e-6))/2e-6 for e in np.eye(12)]).T
assert np.linalg.matrix_rank(J)==6
sol=least_squares(lambda u:coords(x0+J.T@u)-target,np.zeros(6),gtol=1e-14,ftol=1e-14,xtol=1e-14)
x=x0+J.T@sol.x
assert np.max(abs(coords(x)-target))<1e-10 and min(np.diff(np.r_[x,x[0]+12]))>d
print('start offsets',*[round(a,7) for a in x-x0])
for j in (5,6):
    def exponent(s):
        A=product(x,j,s)
        return np.arcsinh(abs(A[0,1]))/(x[j]-x[0]+s)
    z=minimize_scalar(exponent,method='bounded',bounds=(0,d),options={'xatol':1e-12})
    print('slab',j,'depth %.7f'%z.x,'ratio to smaller endpoint %.7f'%(z.fun/min(exponent(0),exponent(d))))
    assert 0<z.x<d and z.fun<min(exponent(0),exponent(d))
    for s in (.02,.09,.16):
        A=product(x,j,s)
        assert abs(np.log(np.linalg.norm(A,2))-np.arcsinh(abs(A[0,1])))<1e-11
high=np.pi/(n*d)
print('high resonance, off-diagonal below 1e-11:',bool(abs(product(x,11,d,high)[0,1])<1e-11))
assert abs(product(x,11,d,high)[0,1])<1e-11
assert abs(np.trace(R(1-d,high)@slab(d,high)))<2
