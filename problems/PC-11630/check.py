"""An ordinary two-link marginal, with no postselection."""
import itertools, numpy as np
from functools import reduce
K=lambda *xs:reduce(np.kron,xs)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.]); I=np.eye(2)
phi=I.reshape(4)/np.sqrt(2)
P=np.outer(phi,phi)
z=[(I+Z)/2,(I-Z)/2]
def test(a,b,c,state):
 h=[(p[0]+p[1])/2 for p in [a,c]]
 d=[(p[0]-p[1])/2 for p in [a,c]]
 vals=np.array([np.trace(state@K(left,mid,right)) for (left,right),mid in zip((h,d),b)])
 return vals,np.sqrt(abs(vals)).sum(),(abs(vals)**(2/3)).sum()
axes=[(Z+X)/np.sqrt(2),(Z-X)/np.sqrt(2)]
bell=[K(Z,Z),K(X,X)]
assert np.allclose(bell[0]@bell[1],bell[1]@bell[0])
for v in [0.,.8,2**(-.25),.9,1.]:
 rho=v*P+(1-v)*np.eye(4)/4
 vals,score,trade=test(axes,bell,axes,K(rho,rho))
 assert np.allclose(vals,[v*v/2]*2)
 print('visibility %.9f  I,J %.9f %.9f  score %.9f  trade %.9f'%(v,*vals,score,trade))
# Flag shared between relay and right. Both parity outputs equal the conditional sign.
B=K(Z,z[0])+K(X,z[1])
flags=(K(z[0],z[0])+K(z[1],z[1]))/2
vals,score,trade=test(axes,[B,B],[I,Z],K(P,flags))
assert abs(score-2**.25)<1e-12 and abs(trade-1)<1e-12
print('separable relay %.9f %.9f  score %.9f  trade %.9f'%(*vals,score,trade))
