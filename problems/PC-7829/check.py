"""Check every mesh point in the low band and the dimer resonance. NumPy only."""
from math import pi,sin,cos,asin
import numpy as np
N=64; D=4.
signs=[1,-1,-1,1,-1,1,-1,-1,1,1,1,-1,1,-1,-1,1]
def F(u):
 return .72/16*sum(s*cos(2*pi*(j+1)*u/N) for j,s in enumerate(signs))
def center(j):
 lo,hi=-.27,.27
 def root(x):
  return sin(pi*x)+(-1)**j*F(j+.5+x)
 assert root(lo)<0<root(hi)
 for _ in range(52):
  mid=(lo+hi)/2
  if root(mid)<0:lo=mid
  else:hi=mid
 assert abs(root(mid))<1.e-12
 return D*(j+.5+mid)
y=np.array([center(i) for i in range(N)])
assert np.max(abs(np.exp(2j*pi*np.outer(np.arange(1,16),y)/(D*N)).sum(axis=1)))<1.e-10
print('first 15 modes zero, center spacings %.6f to %.6f'%(
 np.diff(np.r_[y,y[0]+N*D]).min(),np.diff(np.r_[y,y[0]+N*D]).max()))
layers=[]
end=0
for t in y:
 layers.extend([(1,t-2/3-end),(3,1/6),(1,1.),(3,1/6)])
 end=t+2/3
layers.append((1,N*D-end))
assert min(l for _,l in layers)>0
def run(k):
 a=np.ones_like(k); b=np.zeros_like(k)
 c=b.copy();d=a.copy()
 mx=0.
 for n,w in layers:
  x=n*w*k; u=x*x
  s=np.ones_like(x);r=np.ones_like(x)
  for j in range(10,0,-1):
   s=1-u*s/((2*j)*(2*j+1))
   r=1-u*r/((2*j-1)*(2*j))
  s=x*s
  a,b,c,d=r*a+(s/n)*c,r*b+(s/n)*d,r*c-(n*s)*a,r*d-(n*s)*b
  mx=max(mx,np.max(a*a+b*b+c*c+d*d))
 return 4/(2+a*a+b*b+c*c+d*d),mx
t,m=run(np.arange(10001,dtype=float)*.00001)
assert t.min()>.934 and m<2.292
assert 4/(2+2.30*np.exp(2*.000005*2.30*427))>.925
print('low band mesh minimum %.8f peak prefix norm squared %.8f'%(t.min(),m))
print('slab transmission at pi',4/((3+1/3)**2))
def direct(k):
 A=np.eye(2)
 for n,w in layers:
  v=n*w*k
  A=np.array([[cos(v),sin(v)/n],[-n*sin(v),cos(v)]])@A
 return 4/(2+(A*A).sum())
for delta in [-.10,-.02,-.01,0.,.01,.02,.1]:
 print('k-pi %+.3f transmission %.9g'%(delta,direct(pi+delta)))
