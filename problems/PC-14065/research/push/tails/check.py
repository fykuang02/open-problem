"""Check scalings and noncommuting polynomial/tracial identities."""
from fractions import Fraction as F
import numpy as np
p=F(9,2)
alpha=(1/p-F(1,8))/(F(1,2)-F(1,8))
assert alpha+(1-alpha)/3==F(41,81)
assert 2/p+F(3,54)==F(1,2)
assert 8-12+1+2==-1
assert 8-12+4*(1+2)==8
assert 2+F(2,3)==8-8*F(2,3)==F(8,3)
assert 2-F(3,2)-2+1==-F(1,2)
print('Subdivision, interpolation and absorption exponents verified')
rng=np.random.default_rng(14065)
def mat(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (x+x.conj().T)/(2*np.sqrt(n))
def norm(y,p):
    return np.mean(np.linalg.svd(y,compute_uv=False)**p)**(1/p)
for n in (3,8,15):
    for _ in range(15):
        y,a,b=mat(n),mat(n),mat(n)
        power=np.linalg.matrix_power
        d=power(a,4)-power(b,4)
        s=sum(power(a,i)@(a-b)@power(b,3-i) for i in range(4))
        assert np.allclose(d,s,rtol=1e-12,atol=1e-12)
        assert norm(y@d,2)<=norm(y,4.5)*norm(a-b,4.5)*sum(norm(a,54)**i*norm(b,54)**(3-i) for i in range(4))+1e-11
        u,v=np.diag(a.diagonal()),np.diag(b.diagonal())
        assert norm(y@power(u+v,4),2)**2<=128*(norm(y@power(u,4),2)**2+norm(y@power(v,4),2)**2)+1e-11
print('45 polynomial, Holder and mixed projection examples passed')
