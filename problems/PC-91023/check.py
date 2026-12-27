import numpy as np
from scipy.linalg import expm
from math import atanh,sqrt
X=np.array([[0.,1.],[1.,0.]],complex)
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
eye=np.eye(2)
for j in range(1,101):
    H=sum(1/i for i in range(1,j+3))
    assert sum((i+1)/6**i for i in range(j+1))*2*H<3*H
    for A,B in ((X,-Y),(Y,X)):
        u=.9*j/100
        U=expm(.5*atanh(u)*B)
        assert np.linalg.norm(np.linalg.solve(U,(1j*Z+u*A)@U)-1j*sqrt(1-u*u)*Z)<1.e-12
print("finite derivative costs and 200 basis changes passed")
for k in (4.1,6.,12.,100.):
    T=eye.copy()
    for p in (1.,2.,3.,4.,4.,3.,2.,1.):
        T=expm((1j*k*Z-p*X)/8)@T
    g=np.log(np.linalg.norm(T,2))
    assert g<=atanh(4/k)+1.e-12
    assert abs(abs(T[1,0]/T[1,1])-np.tanh(g))<1.e-12
    assert np.linalg.norm(T.conj().T@Z@T-Z)<1.e-12
print("four passband transfer and reflection checks passed")
