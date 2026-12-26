"""Check common-power contraction and the all-layout counting bound."""
import numpy as np
rng=np.random.default_rng(7732)
psi=rng.normal(size=16)+1j*rng.normal(size=16)
psi/=np.linalg.norm(psi)
def rho(ids):
    rest=[i for i in range(4) if i not in ids]
    a=psi.reshape((2,)*4).transpose(ids+rest).reshape(2**len(ids),-1)
    return a@a.conj().T
def power(r,z):
    e,v=np.linalg.eigh(r)
    return (v*e**z)@v.conj().T
def s(r):
    e=np.linalg.eigvalsh(r)
    return -e@np.log(e)
terms=[(rho([j]),rho([j,j+1])) for j in range(3)]
H=s(rho([0]))+sum(s(c)-s(b) for b,c in terms)
def M(z):
    m=np.kron(power(rho([0]),z/2),np.eye(8))
    for j,(b,c) in enumerate(terms):
        op=power(c,z/2)@np.kron(power(b,-z/2),np.eye(2))
        m=np.kron(np.kron(np.eye(2**j),op),np.eye(2**(2-j)))@m
    return m
def f(z):return np.vdot(psi,M(z)@psi)
h=1.e-6
assert abs((f(h)-f(-h))/(2*h)+H/2)<1e-7
for t in (-3,-.4,0.,1.,5.):
    m=M(1+1j*t)
    assert abs(np.vdot(m,m)-1)<1e-11
    assert np.linalg.norm(m.conj().T@psi)**2+1e-12>=abs(f(1+1j*t))**2
print("common-power derivative and branch trace passed")
for L in [128,512,2048,8192]:
    w=int(np.ceil(np.log(L)))
    p=L**-3
    sp=-p*np.log(p)-(1-p)*np.log1p(-p)
    assert 2*sp*(1+4*w)<1
    print("L",L,"new error <= %.6f, old sum >= %.6f"%
          (L*np.sqrt(sp),np.sqrt(sp/(1+4*w))*(L*L//2-w*L)))
