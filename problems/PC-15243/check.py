import numpy as np
n=18
x=np.arange(n,dtype=float)
x[8]=7+1.e-6
r=.02
a=np.arange(n,dtype=float)+1
V=1.e-4*np.cos(a[:,None]*a[None,:])
m=np.max(abs(V))
z,U=np.linalg.eigh(np.diag(x)+V)
bad={7,8}
sizes=[]
for i,t in enumerate(z):
    near=set(np.where(np.abs(t-x)<=r)[0].tolist())
    assert near
    I=bad if near & bad else near
    assert i in I
    outside=sorted(set(range(n))-I)
    c=np.abs(U[:,i])
    tail=sum(c[outside])
    bound=m*sum(c)*sum(1/np.abs(t-x[outside]))
    assert tail<=bound+1e-12
    sizes.append(len(I))
assert sizes.count(2)==2
print('singleton eigenvectors', sizes.count(1))
print('two-dimensional cluster eigenvectors', sizes.count(2))
print('coefficient tail inequalities checked',len(sizes))
