import numpy as np
from itertools import product
a=.1
s=np.array([a/4,a])
t=.0004
R=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
A=R@np.diag(np.sqrt(1-s*s))
B=R@np.diag(s)
U=np.block([[A,-B],[B,A]])
assert np.linalg.norm(U.T@U-np.eye(4))<1e-12
w,V=np.linalg.eig(A.T)
l=V[:,w.argmax()]
q=np.linalg.det(A)**2+np.linalg.det(B)**2
assert w.max()**4-q>a*a/8
rows=np.array([l@B@np.linalg.matrix_power(A,j) for j in range(3)])
assert all(abs(np.linalg.det(rows[[i,j]]))>1e-11 for i in range(3) for j in range(i))
x=np.array([1,2j])/np.sqrt(5)
y=np.array([3j,1])/np.sqrt(10)
for m in (2,4,8):
    num=0
    for W in product((A,B),repeat=m):
        X,Y=x,y
        for K in W:X,Y=K@X,K@Y
        num+=np.linalg.norm(X)**2*np.linalg.norm(Y)**2-abs(np.vdot(X,Y))**2
    assert abs(num-(1-abs(np.vdot(x,y))**2)*q**m)<1e-11
print('two sectors of dimension 2, every row pair independent')
print('exterior identity passed for word lengths 2,4,8')
print('q / lambda_1^4 = %.8f'%(q/w.max()**4))
