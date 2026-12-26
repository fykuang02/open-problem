import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(14214)
def herm():
    x=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    return (x+x.conj().T)/5
H=herm()
rho=expm(-.8*H)
rho/=rho.trace()
X,Y=herm(),herm()
def V(s,t):
    a,b=s*X/4,t*Y/4
    u,v,w,z=[expm(-1j*(H+p)) for p in (a+b,a-b,-a-b,-a+b)]
    return z.conj().T@w@v.conj().T@u
def test(h):
    T=[(i*j,V(h*i,h*j)) for i in (-1,1) for j in (-1,1)]
    A=sum(k*z for k,z in T)/(4j*h*h)
    A=(A+A.conj().T)/2
    var=np.trace(rho@A@A).real-np.trace(rho@A).real**2
    est=-sum(np.log(np.trace(rho@z)).real for k,z in T)/(2*h**4)
    assert abs(var-est)<2e-5
    print("step",h,"variance %.7f derivative %.7f"%(var,est))
for h in (.04,.02):test(h)
x=2*np.pi*np.arange(1024)/1024
u=np.sin(x)*np.cos(x)
v=2*np.sin(x)**2*np.sin(2*x)
for a in (0.,1.,3.,10.,100.):
    A,B=u-a*v,u+a*v
    r=2*np.mean(A*B)/np.mean(A*A+B*B)
    print("a %.1f ratio %.7f"%(a,r))
assert r<-.999
# Direct finite Fourier summation for arbitrary low-degree fields
f,g=({j:z for j,z in zip((-2,-1,1,2),w)} for w in
      ([1j,.5,.5,-1j],[.2,-.6j,.6j,.2]))
def series(p,m):
    return sum(z*(1j*j)**m*np.exp(1j*j*x) for j,z in p.items())
A=series(f,0)*series(g,-1)
B=series(f,-1)*series(g,0)
for l1,l2 in [(1.,0.),(0.,1.),(.7,-.2)]:
    y=sum(f[i]*f[j]*g[k]*g[l]*(4*l1*(i*j+k*l)-l2*(i+j)*(k+l))/(i*j*k*l)
          for i in f for j in f for k in g for l in g if i+j+k+l==0)
    assert abs(y+4*np.mean(l1*(A*A+B*B)-l2*A*B))<1e-10
print("Fourier contractions verified")
