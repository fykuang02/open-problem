from fractions import Fraction as Q
from math import pi,log
import numpy as np
lo,hi=Q(4,1)/Q(22,7)**2,Q(4,1)/Q('3.14')**2
cl=2-Q(4,3)*(1+hi/(3*(1-hi)))
cu=2-Q(4,3)*(1+lo/3+lo**2/5)
assert cl>Q('.35') and cu<Q('.46') and lo/3>Q('.13')
assert cl+2*(lo-1)/3>-Q('.1') and cu+2*(hi-1)/3<Q('.1')
assert 4*Q('.65')*Q('.015')>Q('.1')**2
print('averaged coefficient bounds verified')
J=np.eye(4,k=-1,dtype=complex)
def entropy(T):
    A=T-T@T@T/3
    x=.5+np.linalg.eigvalsh(A+A.conj().T)/pi
    return -sum(t*log(t)+(1-t)*log(1-t) for t in x)
for R in [2,3]:
    base=entropy(np.linalg.matrix_power(J,R))
    T=J*np.exp(.4j)
    for z in [.43+.24j,-.6+.05j][:R-1]:
        T=T@(J-z*np.eye(4))@np.linalg.inv(np.eye(4)-z.conjugate()*J)
    a=np.linalg.norm(np.linalg.svd(T,compute_uv=False)[4-R:])
    b=np.linalg.norm(T@T)
    bound=4/pi**2*(.65*a*a+.015*b*b-.1*a*b)
    assert base-entropy(T)>=bound>0
    print('R',R,'gap %.9f lower bound %.9f'%(base-entropy(T),bound))
