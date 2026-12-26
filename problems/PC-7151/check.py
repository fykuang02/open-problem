"""Finite calculations for the traveling-wave mixture and resonant witness."""
import numpy as np
w=lambda k:2*np.abs(np.sin(np.pi*k))
target=lambda k:1/(2+np.sin(2*np.pi*k))
def col(N,j,lam):
    m=np.arange(-15,16,2)
    k=j/N
    om=w(k)
    wm=w(m*k)
    D=(m*om)**2-wm**2
    ii=abs(m)>1
    assert np.all(D[ii]>0)
    for l in m[m>1]:
        ix=np.arange(1,l)
        v=4*np.sum((l-ix)*np.sin(np.pi*ix*k)**2)
        assert abs(v-D[m==l].item()/om**2)<1e-9
    diff=np.exp(2j*np.pi*m*k)-1
    diff[(m*j)%N==0]=0
    f=.5*(~ii)
    def cubic(f):
        c=f*diff
        # cubic convolution has harmonics -45,-43,...,45
        return (diff.conj()*np.convolve(c,np.convolve(c,c))[15:31]).real
    for _ in range(28):
        rhs=lam*cubic(f)
        sig=2*rhs[m==1].item()
        f[ii]=rhs[ii]/(D[ii]+m[ii]**2*sig)
    residual=np.max(np.abs((D+m*m*sig)*f-lam*cubic(f)))
    assert residual<1.e-11
    u=np.zeros_like(f)
    good=(j*m)%N!=0
    u[good]=((wm[good]+m[good]*np.sqrt(om**2+sig))*f[good])/np.sqrt(om*wm[good])
    col=np.zeros(N)
    np.add.at(col,(j*m)%N,u**2)
    anomalous=np.zeros(N)
    np.add.at(anomalous,(j*m)%N,u*u[::-1])
    return col[1:],anomalous[1:]
for N in (47,64,90):
    K=np.arange(1,N)/N
    amp2=5*np.log(8/w(K))**2
    U,V=np.array([col(N,j,1.e-4*amp2[j-1]) for j in range(1,N)]).transpose(1,2,0)
    x=np.linalg.solve(U,target(K))
    prob=2*x/(N*w(K)*amp2)
    assert min(prob)>0 and prob.sum()<1
    assert np.max(abs(U@x-target(K)))<1.e-12
    print("N total-wave-prob min-x max-anomalous",N,*(format(a,'.7f') for a in (sum(prob),min(x),max(abs(V@x)))))
a=np.array([.2,.3,.8,.7])
z=np.array([1,1,-1,-1])
assert np.isclose(z@a,-1) and abs(z@w(a))<1.e-12
assert abs(z@(1/target(a)))>3 and abs(np.diff(np.cos(np.pi*a[2:])).item())>.1
print("inverse action mismatch",format(z@(1/target(a)),'.7f'))
