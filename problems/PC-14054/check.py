from math import isqrt
from fractions import Fraction as F
import numpy as np
R=10**9
def G(a):
    assert F(1,4)<a<=1
    b=3*(4*a-1)
    x=(1+F(isqrt(b.numerator*R**2//b.denominator),R))/4
    # lower bound by downward rounding x in explicit extremal expression
    exact=(x**4+(1-x)**4/27)/a**2
    return F(int(R*exact),R)
for p,q in ((F(74,100),F(74,100)),(F(1),F(61,100))):
    print('seed lower bounds for first step inputs',float(p*p*q),float(q))
    for j in range(1,6):
        p=G(p*p*q)
        q=G(q*q*p)
        print(j,'%.9f %.9f'%(p,q))
    assert min(p,q)>=F(99,100)
# Check the turned local gate in the first open spin.
from scipy.linalg import expm
S=3
d=2*S+1
Z=np.diag(np.arange(-S,S+1.))
P=np.diag(np.sqrt([k*(d-k) for k in range(1,d)]),-1)
k=np.kron
I=np.eye(d)
H=k(Z,Z)-(k(P,P.T)+k(P.T,P))/2
G0=expm(-.5*H)
A=G0.reshape(d,d,d,d).transpose(0,2,1,3)[:,::-1,::-1,:].reshape(d*d,d*d)
X=k(P,I)-k(I,P)
assert np.linalg.norm(A-A.T)<1e-11
assert min(np.linalg.eigvalsh(A))>0
assert np.linalg.norm(X@A-A@X)<1e-9
W=np.linalg.eigvalsh(A)[::-1]
assert W[0]>W[1] and W[3]>W[4] and W[1]-W[3]<1e-10
print('spin 3 local turned heat gate, t=1/2')
print('top five',*[f'{z:.7f}' for z in W[:5]])
print('smallest %.7g'%W[-1])

# Read the same n=4 checkerboard in both directions.
def rows(G,l):
    n=G.shape[0]
    d=int(round(n**.5))
    assert d*d==n
    A=G.copy()
    for j in range(1,l): A=k(A,G)
    z=2*l
    perm=list(range(1,z))+[0]
    B=A.reshape([d]*(2*z)).transpose(perm+[z+j for j in perm]).reshape(A.shape)
    return A@B
for S,l in ((1,2),(2,2),(3,1)):
    d=2*S+1
    Z=np.diag(np.arange(-S,S+1.))
    P=np.diag(np.sqrt([k*(d-k) for k in range(1,d)]),-1)
    G=expm(-(.27/l)*(k(Z,Z)-(k(P,P.T)+k(P.T,P))/2))
    A=G.reshape([d]*4).transpose(0,2,1,3)[:,::-1,::-1,:].reshape(d*d,d*d)
    a=np.trace(np.linalg.matrix_power(rows(G,2),l))
    b=np.trace(np.linalg.matrix_power(rows(A,l),2))
    assert abs(a/b-1)<1e-12
    print('n=4 S=%d depth=%d partition %.8f two-axis match to 1e-12'%(S,l,a))
