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

from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import eigsh
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
from scipy.optimize import brentq
t=brentq(lambda z:obs(z,.9,4.888,.2607)[0][4]-.19,.4325,.4326)
a=obs(t,.9,4.888,.2607)[1]
rng=np.random.default_rng(9201)
for R in (7,8):
    for odd in (1,0):
        words_in=[w for w in words(R) if w.count('Y')%2==odd]
        lookup={}
        rows=[];cols=[];vals=[]
        for i,w in enumerate(words_in):
            for u,v in deriv(w).items():
                rows.append(lookup.setdefault(u,len(lookup)))
                cols.append(i)
                vals.append(v)
        B=np.array([1+(w==w[::-1]) for w in words_in])
        C=np.array([1+(u==u[::-1]) for u in lookup])
        M=diags(.4*np.sqrt(C))@csr_matrix((vals,(rows,cols)))@diags(1/np.sqrt(B))
        op=M.T@M
        count=8
        while True:
            vals,V=eigsh(op,k=count,which='SA',tol=1e-11,v0=rng.standard_normal(len(words_in)))
            speeds=np.sqrt(np.abs(vals))
            if speeds[-1]>(.85 if odd else .5):break
            count*=2
        assert np.linalg.norm(op@V-V*vals)<1.e-7
        print('range',R,'odd',odd,'dimension',len(words_in),'minimum nonzero',speeds[0 if odd else 1])
        print('positive speeds under .5',np.sum((speeds<.5)&(speeds>1e-5)))
        if odd:
            weights=np.array([2*a(w) for w in words_in])*np.sqrt(2/B)
            print('odd under .85',np.sum(speeds<.85),'contrast',np.linalg.norm(weights@V[:,speeds<.85]),flush=True)
