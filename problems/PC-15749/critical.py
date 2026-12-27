"""Independent dual-Haar strips at the literature critical probability.
Usage: python -B -I critical.py 2 3 4 5 6 7
"""
import numpy as np
import sys
from numba import njit
from concurrent.futures import ThreadPoolExecutor
from threadpoolctl import threadpool_limits
threadpool_limits(1)

def gates(rng, n):
    # Uniform unit quaternions for four independent SU(2) rotations.
    a=rng.standard_normal((4,n,4))
    a/=np.linalg.norm(a,axis=2,keepdims=True)
    c=a[:,:,0]+1j*a[:,:,1]
    d=a[:,:,2]+1j*a[:,:,3]
    u=np.stack([c,d,-d.conj(),c.conj()],-1).reshape(4,n,2,2)
    def pair(x,y):return (x[:, :,None,:,None]*y[:,None,:,None,:]).reshape(n,4,4)
    e=np.exp(-1j*np.pi/4*rng.uniform(0,np.pi,n))
    diag=np.stack([e,-1j*e.conj(),-1j*e.conj(),e],axis=-1)
    ans=pair(*u[:2])@(diag[:,:,None]*pair(*u[2:])[:,[0,2,1,3]])
    x=ans[0].reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
    assert np.max(abs(x@x.conj().T-np.eye(4)))<1e-12
    return ans

@njit(fastmath=True,nogil=True)
def gate(rho,U,step):
    for a in range(0,len(rho),step*4):
        for b in range(a,a+step):
            c=b+step
            d=c+step
            e=d+step
            x,y,z,w=rho[b],rho[c],rho[d],rho[e]
            rho[b]=U[0,0]*x+U[0,1]*y+U[0,2]*z+U[0,3]*w
            rho[c]=U[1,0]*x+U[1,1]*y+U[1,2]*z+U[1,3]*w
            rho[d]=U[2,0]*x+U[2,1]*y+U[2,2]*z+U[2,3]*w
            rho[e]=U[3,0]*x+U[3,1]*y+U[3,2]*z+U[3,3]*w

@njit(nogil=True)
def run(L,T,gs,measure,rand):
    D=2**L
    t=0
    # Blocks correspond to ff, af, fa, aa. Hidden revealed phases
    # absorbed into next gates by Haar invariance.
    rho=np.zeros(4*D*D,np.complex128)
    for i in range(4*D):
        rho[i*D+i%D]=1./D
    val=np.zeros(2)
    p=np.empty(4)
    for layer in range(2*T):
        for j in range(layer%2,L-1,2):
            gate(rho,gs[t],D<<j)
            gate(rho,gs[t].conjugate(),1<<j)
            t+=1
        for j in range(L):
            if not measure[layer,j]:continue
            bit=1<<j
            for k in range(4):
                offset=k*D*D
                x=y=0.
                for i in range(D):
                    if i&bit: x+=rho[offset+i*(D+1)].real
                    else: y+=rho[offset+i*(D+1)].real
                assert abs(x+y-1)<1e-8
                p[k]=max(0.,min(1.,x/(x+y)))
            # Conditional expectation of the log cross ratio under ff.
            for one in (False,True):
                a,b,c,d=[x if one else 1.-x for x in p]
                if a>0:
                    assert min(b,c,d)>0.
                    val[layer//T]+=a*np.log(a*d/(b*c))
            outcome=rand[layer,j]<p[0]
            for k in range(4):
                offset=k*D*D
                norm=1./(p[k] if outcome else 1.-p[k])
                for i in range(D*D):
                    if ((i&bit)!=0)==outcome and ((i&(bit*D))!=0)==outcome:
                        rho[offset+i]*=norm
                    else:rho[offset+i]=0.
        if layer%2==1:
            for k in range(1,4):
                edge=(k&1)+(D//2 if k&2 else 0)
                for i in range(D*D):
                    if (i^(i>>L))&edge: rho[k*D*D+i]=0.
    return val*L/(2*np.pi*T)

def trial(pair):
    L,rep=pair
    T=64*L**2
    rng=np.random.default_rng([15749,L,rep])
    return run(L,T,gates(rng,T*(L-1)),rng.random((2*T,L))<.14,rng.random((2*T,L)))

if __name__=='__main__':
    trial((2,999))
    with ThreadPoolExecutor(max_workers=3) as pool:
        for L in map(int,sys.argv[1:]):
            n=32 if L<=8 else 3
            for i,vals in enumerate(pool.map(trial,[(L,j) for j in range(n)])):
                print(L,64*L**2,i,*vals,flush=True)

