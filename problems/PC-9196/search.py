"""Optional floating point search for the rational local certificate."""
import itertools, sys
import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize import minimize

def words(w):
    return [v for v in itertools.product((0,1),repeat=w)
            if all(a+b<2 for a,b in zip(v,v[1:]))]

def data(w,field):
    W=words(w)
    D=len(W)
    H=np.zeros((D,D))
    M=np.array([v[0]-v[1] for v in W],float)
    for i,v in enumerate(W):
        H[i,i]=-2*field*sum(v[::2])+2*field*sum(v[1::2])
        for j in range(1,w-1):
            if v[j-1]+v[j+1]==0:
                H[i,W.index(v[:j]+(1-v[j],)+v[j+1:])]=1
    X=words(w-2)
    def embed(a,b,p,sign):
        C=np.zeros_like(H)
        for i,v in enumerate(W):
            if v[p:p+w-2]!=a: continue
            y=v[:p]+b+v[p+w-2:]
            if y in W:
                j=W.index(y)
                C[i,j]=1
                C[j,i]=sign
        return C
    out={}
    for i,a in enumerate(X):
        for j,b in enumerate(X):
            if i>j:continue
            if sum(a+b)%2==0:
                out[('T',i,j)]=embed(a,b,0,1)-embed(a,b,2,1)
            elif a[0]==b[0] and a[-1]==b[-1]:
                F=embed(a,b,1,-1)
                out[('F',i,j)]=H@F-F@H
    return np.diag(M),out

def run(w,field,name):
    M,out=data(w,field)
    C=csr_matrix(np.array(list(out.values())).reshape(len(out),-1))
    x=np.zeros(len(out))
    def fun(y):
        Z=M+(C.T@y).reshape(M.shape)
        s,V=np.linalg.eigh(Z)
        p=np.exp(beta*(s-s.max()))
        G=(V*(p/p.sum()))@V.T
        return s.max()+np.log(p.sum())/beta,C@G.ravel()
    for beta in (8,50,300,2000,10000):
        res=minimize(fun,x,method='L-BFGS-B',jac=True,
                     options={'maxiter':600,'ftol':1.e-13,'gtol':1.e-10})
        x=res.x
        print(w,field,len(x),beta,res.nit,round(res.fun,7),flush=True)
    if name!='-':
        with open(name,'w',encoding='ascii') as f:
            for key,v in zip(out,x):
                a=int(round(v*1000000))
                if a: print(*key,a,file=f)

if __name__=='__main__':
    run(int(sys.argv[1]),float(sys.argv[2]),sys.argv[3])
