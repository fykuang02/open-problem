"""Floating comparison for the same positive window. See certificate.py for the separate rigorous check."""
import numpy as np
from math import comb
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
threadpool_limits(1)
h=np.array([[0,-1,-.35],[-1,.6,-.7],[-.35,-.7,-.4]])
b=np.array([0,np.sqrt(.7),1j*np.sqrt(.3)])
dvec=np.array([0,np.sqrt(.3),-1j*np.sqrt(.7)])

def run(N):
    basis=[(i,j,N-i-j) for i in range(N+1) for j in range(N+1-i)]
    index={v:i for i,v in enumerate(basis)}
    D=len(basis)
    H=np.zeros((D,D),order='F')
    r=np.zeros(D,complex)
    s=r.copy()
    for i,v in enumerate(basis):
        H[i,i]=3.*sum(x*(x-1) for x in v)/N
        for j,k in np.ndindex((3,3)):
            if v[k]==0:continue
            w=list(v)
            w[k]-=1
            w[j]+=1
            H[index[tuple(w)],i]+=h[j,k]*np.sqrt(v[k]*w[j])
        if v[0]==0:
            j=v[1]
            r[i]=np.sqrt(float(comb(N,j)))*b[1]**j*b[2]**(N-j)
            s[i]=r[i]/np.sqrt(N)*(j*dvec[1]/b[1]+(N-j)*dvec[2]/b[2])
    assert np.allclose(np.array([r,s]).conj()@np.array([r,s]).T,np.eye(2))
    assert np.allclose(H,H.T)
    E,V=eigh(H,driver="evd",overwrite_a=True)
    del H
    c,e=V.T@r,V.T@s
    rows=np.cumsum([0]+list(range(N+1,0,-1)))
    def collect(x):
        return np.add.reduceat(x,rows[:-1],axis=0)
    def sq(x):return np.sum(abs(x)**2,axis=0)

    def Dform(x):
        return sq(collect(x))-sq(x)
    def bil(x,y):
        return (np.vdot(collect(x),collect(y))-np.vdot(x,y)).real
    def phase(t):
        a=np.exp(-1j*E[:,None]*t[None,:])
        return (V@(a*c[:,None])).conj()*(V@(a*e[:,None]))
    m=N//2
    def W(t):
        x=np.exp(-.6*t)
        return .6*(m+1)*x*(1-x)**m
    z0=(V*V)@(c.conj()*e)
    tc=np.arange(.125,24,.25)
    wc=W(tc)*.25
    zc=phase(tc)
    cf=sq(zc)@wc
    cd=Dform(zc)@wc
    counts=2048
    t=np.arange(counts)*(32/counts)
    f=d=0.
    a=np.zeros(D,complex)
    for times in np.array_split(t,8):
        w=W(times)*(32/counts)
        z=phase(times)
        f+=sq(z)@w
        d+=Dform(z)@w
        a+=z@w
    # Split the static contraction from its interference with oscillatory terms.
    A=Dform(z0)
    mix=2*bil(z0,a-z0)
    print(N,*('%.8g'%y for y in (f,d,d/f,A,mix,d-A-mix,Dform(a),d-Dform(a),cf,cd)),flush=True)


print('N F D D/F static cross dyn window_mean window_cov coarse_F coarse_D')
for n in (24,36,48,64,80,96):
    run(n)
