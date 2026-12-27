import numpy as np
x=np.arange(-256,256)
k=2*np.pi*np.fft.fftfreq(len(x))
for t in (1,3,12):
    u=np.fft.fftshift(np.fft.ifft(np.exp(-2j*t*np.cos(k))))
    p=abs(u)**2
    assert abs(p@x**2-2*t*t)<1e-9
    assert abs(p@x**4-6*t**4-2*t*t)<1e-7
    assert p[abs(x)>=t].sum()>=1/8
    print('time',t,'second and fourth moments verified')
n=13
A=np.diag(np.ones(n-1),1)
A=A+A.T
H=np.kron(A,np.eye(n))+np.kron(np.eye(n),A)
H[n*n//2,n*n//2]=20
D,U=np.linalg.eigh(H)
assert D[-1]>=20
dist=abs(np.arange(n)-n//2)
for m in range(1,6):
    assert np.linalg.norm(U[:,-1].reshape(n,n)[dist[:,None]+dist[None,:]>=m])<=2*(4/20)**m
print('two-dimensional transverse trap: five tail tests passed')
