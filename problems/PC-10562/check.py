import numpy as np
M,P,E=4.,7.,2.
k=P/M
print('windings, length, energy, momentum, max gradient, max energy density')
for n in (20,200,2000,20000):
    L=2*np.pi*n/k
    z=M/L
    r=np.sqrt(z*(2-z))
    v=4*E/(L*r**4*k**4)
    A=np.sqrt((-3+np.sqrt(9+1.5*(v-1)))/.75)
    u=np.arange(8192)*(2*np.pi/8192)
    s=k*(1+A*np.cos(2*u))
    e=(r*s)**4/4
    assert abs(L*e.mean()-E)<1.e-10 and abs(z*L*s.mean()-P)<1.e-10
    assert abs(np.exp(1j*(u+A/2*np.sin(2*u))).mean())<1.e-10
    print(n,*(format(x,'.7f') for x in (L,L*e.mean(),L*z*s.mean(),r*max(abs(s)),e.max())))
x=np.linspace(-20.,20.,40001)
dx=x[1]-x[0]
th=1.5*np.exp(-x*x/3)
ph=x+.4*np.sin(2*x)
m=np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)]).T
der=lambda v:np.gradient(v,dx,axis=0,edge_order=2)
w=der(m)
u=np.sum(w*w,axis=1)[:,None]*w
J=np.cross(m,u)[:,2]
mt=-np.cross(m,der(u))
assert np.max(abs(der(J)+mt[:,2]))<.0002
z=np.sum((m-np.array([0,0,1]))**2,axis=1)/2
K=np.linalg.norm(der(w),axis=1).max()
print('cut, gradient ratio, flux ratio relative to KVM')
for i in [16000,19000,20000,21000,23000]:
    V=np.linalg.norm(w[i:],axis=1).max()
    mass=z[i:].sum()*dx
    a=V**5/(768*K**3*mass)
    b=abs(J[i:]).sum()*dx/(K*V*mass)
    assert a<1 and b<310
    print(*(format(s,'.7g') for s in (x[i],a,b)))
