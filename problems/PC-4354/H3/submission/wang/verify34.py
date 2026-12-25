"""Unrotated n=3/4 integer trial using the Wang strip and its integer conventions.
The open Hamiltonian contraction here uses no gate insertions or floating tolerances.
Reference: https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/energy/check_upper_exact.py
"""
from pathlib import Path
import sys, os, time, hashlib, math, json
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']=os.environ['MKL_NUM_THREADS']='1'
from concurrent.futures import ProcessPoolExecutor
import numpy as np
FOLDER=Path(__file__).resolve().parent
X,Y,L=16,4,64
charges=((0,0),(1,0),(0,1),(1,1))
def need(ok):
    if not ok: raise ArithmeticError("n=3/4 trial check failed")
def readtrial():
    path=FOLDER/'n34.npz'
    with np.load(path,allow_pickle=False) as stream:
        need((int(stream['Lx']),int(stream['Ly']),int(stream['N']))==(X,Y,48))
        blocks=stream['rec']; data=stream['body']
        need(hashlib.sha256(blocks.tobytes()).hexdigest()=='b9e7d904cd74829ef9752adf6c85d838943610023aa45470819bd87626f6ad95')
        digest=hashlib.sha256(data.tobytes()).hexdigest()
        need(digest=='8ad19b53a380215dda0225dc04511f89aa551c838f59558686899af151fd5bf5')
        need(data.dtype==blocks.dtype==np.int16)
        need(data.ndim==1 and blocks.ndim==2 and blocks.shape[1]==9)
        data=data.astype(np.int64)
    def split(dims):
        spans={}; last={}
        for (n,j),d in sorted(dims.items()):
            need(n>=j and (n-j)%2==0)
            for a in range((n-j)//2,(n+j)//2+1):
                c=(a,n-a); pos=last.get(c,0)
                spans.setdefault(c,{})[(n,j)]=slice(pos,pos+d); last[c]=pos+d
        return spans,last
    bysite=[{} for i in range(L)]
    dims=[{} for i in range(L+1)]
    pos=0
    for i,n,j,b,h,m,k,r,c in blocks.tolist():
        need(0<=i<L and r>0 and c>0 and 0<=j<=i and 0<=k<=i+1 and m==n+b and b in (0,1,2))
        need(dims[i].setdefault((n,j),r)==r and dims[i+1].setdefault((m,k),c)==c)
        index=((n,j),b,(m,k))
        need(index not in bysite[i])
        bysite[i][index]=data[pos:pos+r*c].reshape(r,c)
        pos+=r*c
    need(pos==len(data) and dims[0]=={(0,0):1} and dims[-1]=={(48,0):1})
    allA=[]; bound=1
    left,ls=split(dims[0])
    for i in range(L):
        right,rs=split(dims[i+1])
        need(max(rs.values())<=256)
        site=[{} for _ in range(4)]; g=0
        for dst,dr in right.items():
            G=np.zeros((rs[dst],rs[dst]),np.int64)
            for s,(u,v) in enumerate(charges):
                src=dst[0]-u,dst[1]-v
                if src not in left:continue
                m=src[0]-src[1]
                A=np.zeros((ls[src],rs[dst]),np.int64)
                for lab,row in left[src].items():
                    j=lab[1]
                    for end,col in dr.items():
                        B=bysite[i].get((lab,u+v,end))
                        if B is None:continue
                        factor=1 if u+v!=1 or end[1]==j+1 else (-(j-m)//2 if u else (j+m)//2)
                        A[row,col]=factor*B
                if A.any():
                    need(int(abs(A).max())<2**20)
                    site[s][dst]=A
                    G+=A.T@A
            g=max(g,int(abs(G).sum(axis=1).max()))
        need(g>0)
        bound*=g
        allA.append(site)
        left,ls=right,rs
    return allA,bound,digest
def start():
    global sites
    sites,_,_=readtrial()
def runprime(p):
    def reduce(x):
        need(x.dtype==np.int64)
        y=(x+(p//2))%p-(p//2)
        need(-2**21 <= y.min() and y.max() <= 2**21)
        return y
    def sub(t,s):
        ch=charges[s]; return (t[0]-ch[0],t[1]-ch[1])
    # In each environment a fixed difference of the two spin-count vectors
    # is carried. The key is the count vector in the ket.
    norm={(0,0):np.ones((1,1),dtype=np.int64)}
    ener={}
    opened={}
    for i,A in enumerate(sites):
        def sandwich(dest,env,left,right,z,delta=(0,0)):
            for dst,R in A[right].items():
                x=env.get(sub(dst,right))
                if x is None:continue
                bra=dst[0]+delta[0],dst[1]+delta[1]
                B=A[left].get(bra)
                if B is None:continue
                mat=z*reduce(B.T@reduce(x@R))
                if dst in dest: dest[dst]+=mat
                else: dest[dst]=mat
        def advance(env):
            out={}
            for s in range(4):sandwich(out,env,s,s,1)
            return out
        vnorm=advance(norm)
        vener=advance(ener)
        sandwich(vener,norm,3,3,8)
        op={}
        terms=(((0,1,1),(2,3,1)),((0,2,1),(1,3,-1)))
        for (j,spin),P in opened.items():
            if i-j==Y or i-j==1 and i%Y:
                for l,r,z in terms[spin]:
                    sandwich(op,P,l,r,-z)
        for dst,mat in op.items():
            diff=mat+mat.T
            if dst in vener:vener[dst]+=diff
            else:vener[dst]=diff
        new={}
        for (j,spin),P in opened.items():
            if i-j<Y and j+Y<L:
                g=new[j,spin]={}
                for s,z in enumerate([1,-1,-1,1]):sandwich(g,P,s,s,z,charges[spin+1])
        if i+Y<L or (i+1)%Y:
            for spin in (0,1):
                g=new[i,spin]={}
                for l,r,z in terms[spin]:
                    sandwich(g,norm,r,l,z if l==0 else -z,charges[spin+1])
        norm={k:reduce(m) for k,m in vnorm.items()}
        ener={k:reduce(m) for k,m in vener.items()}
        opened={k:{t:reduce(m) for t,m in g.items()} for k,g in new.items()}
    return p,int(norm[24,24][0,0])%p,int(ener[24,24][0,0])%p
def run(workers):
    t=time.time()
    _,B,fingerprint=readtrial()
    print('Integer trial body SHA-256',fingerprint,flush=True)
    limit=2*(8*L+2*(2*L-X-Y))*B
    primes=[]; product=1
    for p in range(2**22-1,2**21,-2):
        if all(p%k for k in range(3,math.isqrt(p)+1,2)):
            primes.append(p);product*=p
            if product>limit:break
    need(product>limit)
    nu=h=0; m=1
    print('primes',len(primes),'B bits',B.bit_length(),flush=True)
    with ProcessPoolExecutor(max_workers=workers,initializer=start) as ex:
        for i,(p,r,s) in enumerate(ex.map(runprime,primes),1):
            inv=pow(m,-1,p)
            nu+=m*((r-nu)*inv%p)
            h+=m*((s-h)*inv%p)
            m*=p
            if i==1 or i%10==0: print('verified',i,'elapsed',round(time.time()-t,1),flush=True)
    if 2*h>m:h-=m
    need(0<nu<=B and 2*abs(h)<limit)
    print('norm',nu,'energy numerator',h)
    print('energy per site upper in billionths',-(-h*10**9//(L*nu)))
    saved=json.loads((FOLDER/'trial34.json').read_bytes())
    need(nu==int(saved['norm']) and h==int(saved['energy']))
    need(10**9*h<-858591473*L*nu)
    print('PASS energy per site < -858591473/10^9, reproduced both stored integers')
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 3)
