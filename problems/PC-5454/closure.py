"""Minimum-relative-entropy closure, peak comparison and blocked jackknife."""
import os
for s in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[s]='1'
import numpy as np
from math import pi
from flight import phi,edges,times

def change(X,target):
    mu=X.mean(0)
    U=X-mu
    a,Q=np.linalg.eigh((U.T@U)/len(X))
    ind=a>1.e-10
    H=Q[:,ind]/np.sqrt(a[ind])
    Y=np.ascontiguousarray(U@H)
    dst=(target-mu)@H
    z=np.zeros_like(dst)
    for step in range(45):
        logp=Y@z
        p=np.exp(logp-logp.max())
        p/=p.sum()
        m=p@Y
        if max(abs(m-dst))<1.e-10:break
        dz=np.linalg.solve((Y.T*p)@Y-np.outer(m,m),dst-m)
        z+=dz/max(1.,np.max(np.abs(Y@dz))/3)
    assert max(abs(p@X-target))<1e-8
    return p

def summary(h,r):
    n=h.shape[1]
    V=n*pi/(6*phi)
    tag=h.reshape(-1,len(edges))
    U=np.repeat(h.mean(axis=1)[:,:-1],n,axis=0)
    X=np.column_stack([U,tag])
    mean=X.mean(axis=0)
    g=tag.mean(axis=0)[:4]*V/(n-1)/(4*pi/3*np.diff(edges[:5]**3))
    intg=g@(np.diff(edges[:5]**2)/2)
    W=(n-1)*(n-2)/2 * 8*pi*pi/V**2 * intg**3
    target=mean.copy()
    target[-1]=W
    p=change(X,target)
    R=r.reshape(-1,len(times))
    def ng(w):
        return 3*((3/5)*(w@(R*R))/(w@R)**2-1)
    A=ng(np.ones(len(p))/len(p))
    B=ng(p)
    i,j=np.argmax(A),np.argmax(B)
    assert max(abs(p@X-target))<1e-8
    return np.r_[mean[-1],W,1/(p@p)/len(p),p.max()*len(p),A[i],B[j],B[j]-A[i],times[i],times[j],A[0],A[-1],B[0],B[-1],A,B]

def run(n):
    a,b=[],[]
    for j in range(12):
        with np.load(f'sample{n}-{j}.npz') as v:
            a.append(v['h'])
            b.append(v['sq'])
    full=summary(np.concatenate(a),np.concatenate(b))
    jack=np.array([summary(np.concatenate(a[:i]+a[i+1:]),np.concatenate(b[:i]+b[i+1:])) for i in range(12)])
    se=jack.std(axis=0)*np.sqrt(11)
    print('N',n,'samples',len(a)*len(a[0]))
    for label,v,e in zip('Wmeas Wfact ESS_fraction max_weight_relative A_meas A_factorized difference t_meas t_factorized start_meas end_meas start_fact end_fact'.split(),full,se):
        print(label,'%.6f %.6f'%(v,e))
    print('half-trajectory chain checks (Wmeas, A, A_fact, difference)')
    for sl in [slice(0,len(a[0])//2),slice(len(a[0])//2,None)]:
        z=summary(np.concatenate([x[sl] for x in a]),np.concatenate([x[sl] for x in b]))
        print(' '.join('%.6f'%t for t in z[[0,4,5,6]]))
    print('time measured factored')
    for t,u,v in zip(times,full[13:13+len(times)],full[13+len(times):]):
        print('%.6f %.6f %.6f'%(t,u,v))
if __name__=='__main__':
    run(54)
