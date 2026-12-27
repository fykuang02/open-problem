"""Energy-matched states, entropy derivative and commutator eigenspaces."""
import os
for k in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
def obs(t,x,p,e):
    U=np.array([[np.cos(t)*np.cos(x)*np.exp(.5j*e),np.cos(t)*np.sin(x)*np.exp(-.5j*e)],[0,0]])
    D=np.array([[0,0],[np.sin(t)*np.sin(x)*np.exp(1j*(p-.5*e)),np.sin(t)*np.cos(x)*np.exp(1j*(p+.5*e))]])
    A=np.array([U,D])
    I,X,Y,Z=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
    aux=[]
    for op in (I,X,Y,Z):
        aux.append(sum(np.kron(V,W.conj())*op[j,i] for i,V in enumerate(A) for j,W in enumerate(A)))
    vals,R=np.linalg.eig(aux[0])
    idx=np.argmax(np.abs(vals))
    l=np.linalg.inv(R)[idx];r=R[:,idx];aux=np.array(aux)/vals[idx]
    def avg(s):
        a=l
        for i in s:a=a@aux['IXYZ'.index(i)]
        return (a@r).real
    q=np.linalg.eigvals(l.reshape(2,2).T@r.reshape(2,2)).real
    return np.array([avg('X'),avg('Y'),avg('Z'),avg('ZZ'),avg('X')+avg('ZZ')+.4*avg('Z'),-q@np.log(q)]),avg,A
from itertools import product
from collections import defaultdict
from math import sqrt
def words(k):
    return [(''.join(w)) for l in range(1,k+1) for w in product("IXYZ",repeat=l)
            if w[0]!='I' and w[-1]!='I' and w<=w[::-1]]
def deriv(w):
    s="I"+w+"I"
    out=defaultdict(int)
    # 5 i [H,.]/2
    for a,c in [('X',5),('Z',2),('ZZ',5)]:
        for i in range(len(s)-len(a)+1):
            phase=1+0j;u=list(s)
            for j,b in enumerate(a,i):
                if u[j]=='I':u[j]=b
                elif u[j]==b:u[j]='I'
                else:
                    phase*=1j if b+u[j] in ('XY','YZ','ZX') else -1j
                    u[j]=next(x for x in 'XYZ' if x!=u[j] and x!=b)
            if phase.imag:
                z=''.join(u).strip('I')
                out[min(z,z[::-1])]-=int(phase.imag)*c
    return out
def gram(r,odd):
    W=[w for w in words(r) if w.count('Y')%2==odd]
    out=[deriv(w) for w in W]
    Y=sorted(set().union(*out));idx={w:i for i,w in enumerate(Y)}
    q=np.zeros((len(Y),len(W)),dtype=np.int64)
    for i,col in enumerate(out):
        for w,v in col.items():q[idx[w],i]=v
    def norm(w):return 1+(w==w[::-1])
    from scipy.sparse import csr_matrix
    a=csr_matrix(q)
    G=(a.T@a.multiply(np.array([norm(w) for w in Y])[:,None])).toarray()
    B=np.diag(np.array([norm(w) for w in W]))
    return W,G,B
from scipy.optimize import brentq
from scipy.linalg import svd, expm, eigh
def entropy(s):
    p=s*s
    return -p@np.log(p)
def canon(par):
    A=obs(*par)[2]
    B=A[0]+A[1]
    T=abs(B)**2
    vals,V=np.linalg.eig(T)
    i=vals.argmax()
    lam=vals[i]
    r=abs(V[:,i])
    l=abs(np.linalg.inv(V)[i])
    _,s,Y=svd(np.sqrt(l[:,None]*r/lam)*B)
    G=np.stack([np.outer(Y[:,j],B[j]*np.sqrt(r/(r[j]*lam))@Y.conj().T) for j in (0,1)],axis=1)/s
    assert np.max(abs((G*s).reshape(2,4)@(G*s).reshape(2,4).conj().T-np.eye(2)))<1e-11
    return s,G

def run(par,dt,cut):
    s,A=canon(par)
    b,B=s,A
    X=np.array([[0,1],[1,0]])
    Z=np.diag([1,-1])
    H=np.kron(Z,Z)+(np.kron(X+.4*Z,np.eye(2))+np.kron(np.eye(2),X+.4*Z))/2
    F=expm(-1j*dt*H)
    G=expm(-.5j*dt*H)
    total=0.
    def step(A,s,B,b,U):
        nonlocal total
        d=len(b)
        ab=(A*s).reshape(d*2,-1)@B.reshape(-1,2*d)
        z=(ab.reshape(d,4,d).transpose(0,2,1)@U.T).transpose(0,2,1).reshape(d,2,2,d)
        z=(z*b*b[:,None,None,None]).reshape(2*d,2*d)
        V,n,W=svd(z,check_finite=False)
        m=min(cut,np.count_nonzero(n>1.e-12))
        total+=n[m:]@n[m:]
        return V[:,:m].reshape(d,2,m)/b[:,None,None], n[:m]/np.linalg.norm(n[:m]), W[:m].reshape(m,2,d)/b
    out=[]
    for t in np.arange(.5,3.01,.5):
        for j in range(round(.5/dt)):
            if j==0:A,s,B=step(A,s,B,b,G)
            else:A,s,B=step(A,s,B,b,F)
            B,b,A=step(B,b,A,s,F)
        A,s,B=step(A,s,B,b,G)
        out.append(entropy(s))
    return np.array(out),total
th0=brentq(lambda z:obs(z,.9,4.888,.2607)[0][4]-.19,.4325,.4326)
target=obs(th0,.9,4.888,.2607)[0][-1]
def state(t):
    x=.9
    e=brentq(lambda e:obs(t,x,0,e)[0][-1]-target,1e-5,1.55)
    f=lambda p:obs(t,x,p,e)[0][4]
    a,b,c=f(0),f(np.pi),f(np.pi/2)
    d=(a+b)/2
    arg=np.arctan2(c-d,a-d)
    phase=np.arccos((.19-d)/np.hypot(c-d,a-d))
    p=(arg-phase)%(2*np.pi)
    par=t,x,p,e
    obs0=obs(*par)[0]
    assert np.max(abs(obs0[4:]-[.19,target]))<1e-10
    assert abs(entropy(canon(par)[0])-target)<1e-10
    return par
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
def modes(r):
    sets=[]
    for odd in [0,1]:
        W,G,B=gram(r,odd)
        e,Q=eigh(.16*G,B,subset_by_index=[0,4])
        for speed,q in zip(np.sqrt(abs(e)),Q.T):
            if speed>1e-5:
                sets.append((speed,W,np.sqrt(2)*q,q*np.sqrt(B.diagonal())))
    return sorted(sets,key=lambda tup:tup[0])
def measure():
    refs=[(r,j,m) for r in range(3,7) for j,m in enumerate(modes(r)[:3])]
    last=None
    for n in (7,8):
        W=words(n)
        ids={w:i for i,w in enumerate(W)}
        entries=[(ids[u],i,v*.4*np.sqrt((1+(u==u[::-1]))/(1+(w==w[::-1])))) for i,w in enumerate(W) for u,v in deriv(w).items() if u in ids and v]
        a,b,v=zip(*entries)
        K=coo_matrix((v,(a,b)),shape=(len(W),)*2).tocsr()
        assert abs(K+K.T).max()<1e-12
        M=np.zeros((len(W),len(refs)))
        for j,(r,i,(s,w,q,z)) in enumerate(refs):
            M[[ids[x] for x in w],j]=z
        assert np.max(abs((M*M).sum(axis=0)-1))<1e-10
        y=(M*expm_multiply(K*2.09,M,traceA=0.)).sum(axis=0)
        for (r,i,(s,w,q,z)),val in zip(refs,y):
            print(n,r,i,'%.7f %.7f'%(s,val))
        if last is not None: print('change',np.max(abs(y-last)))
        last=y
    return refs,y
refs,y=measure()
r=next(r for r in range(3,7) if all(y[k]>=2/3 for k,(i,j,_) in enumerate(refs) if i==r and j<2))
assert r==5
V=modes(r)
T=np.r_[th0+np.linspace(-.04,.04,13),np.linspace(.94,1.18,13)]
states=[state(t) for t in T]
features=[]
targetS=[]
discard=0.
diff=0.
print("S0",target)
print("theta phi eta means1,2 X Z S(.5:3)")
for par in states:
    arr,avg,_=obs(*par)
    def val(mode):
        _,w,q,_=mode
        return q@np.array([avg(s) for s in w])
    feat=[val(mode) for mode in V[:4]]+list(arr[[0,2]])
    fast,d1=run(par,.025,36)
    slow,d2=run(par,.0125,60)
    diff=max(diff,max(abs(fast-slow)))
    discard=max(discard,d2)
    print(" ".join("%.6f"%v for v in [par[0],*par[2:],*feat[:2],*feat[4:],*slow]),flush=True)
    features.append(feat)
    targetS.append(slow)
print("max step/cap change %.3g max discarded sum %.3g"%(diff,discard))
S=np.array(targetS)
print("near/far means",S[:13].mean(axis=0),S[13:].mean(axis=0))
X=np.array(features)
def rmse(v):return np.sqrt((v*v).mean())
for label,cols in [('constant',[]),('slow',[0,1]),('next',[2,3]),('local',[4,5])]:
    A=np.c_[np.ones(len(X)),X[:,cols]]
    for split in ['pair','block']:
        group=np.arange(len(X))%13 if split=='pair' else np.arange(len(X))//13
        pred=np.zeros_like(S)
        for k in np.unique(group):
            test=group==k
            pred[test]=A[test]@np.linalg.lstsq(A[~test],S[~test],rcond=None)[0]
        err=pred-S
        print(label,split,'all late near far %.6f %.6f %.6f %.6f'%(rmse(err),rmse(err[:,3:]),rmse(err[:13]),rmse(err[13:])))
