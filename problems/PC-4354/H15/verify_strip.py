from pathlib import Path
import os, hashlib
from fractions import Fraction as F
os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']=os.environ['MKL_NUM_THREADS']='1'

import numpy as np
FOLDER=Path(__file__).resolve().parent
X,Y,L=32,4,128
charges=((0,0),(1,0),(0,1),(1,1))
def need(ok):
    if not ok: raise ArithmeticError("strip trial check failed")
def readtrial(path=FOLDER/'source.npz'):
    need(hashlib.sha256(path.read_bytes()).hexdigest()=="35f19ed177f2c44cbe21c47e81b0d25dc371d05c65f2ba64d00a35dbb2af7266")
    with np.load(path,allow_pickle=False) as stream:
        need((int(stream['Lx']),int(stream['Ly']),int(stream['N']))==(X,Y,112))
        blocks=stream['rec']; data=stream['body']

        digest=hashlib.sha256(data.tobytes()).hexdigest()
        need(digest=="0993ebe33d18a23dd868f549deab0f4fc8fda9d7aeb279a0ea8c8edba9037ac2")
        need(hashlib.sha256(blocks.tobytes()).hexdigest()=="28b646a5e8b3eec84e198d7e7e44946f6e25eb977354c3ca2352d1b970ae276e")

        need(data.dtype==blocks.dtype==np.int16)
        need(data.ndim==1 and blocks.ndim==2 and blocks.shape[1]==9)
        data=data.astype(np.int64)
    return expand(blocks,data,L,112,digest)

def expand(blocks,data,L,particles,digest):
    need((L,particles) in [(128,112),(64,48)])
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
    need(pos==len(data) and dims[0]=={(0,0):1} and dims[-1]=={(particles,0):1})
    allA=[]; bound=1
    left,ls=split(dims[0])
    for i in range(L):
        right,rs=split(dims[i+1])
        need(max(rs.values())<=512)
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

Q=1<<20
def sub(t,s):
    ch=charges[s]
    return t[0]-ch[0],t[1]-ch[1]

def balance(sites):
    old={(0,0):np.ones((1,1))}
    gram_bound=1
    peak=0
    for j,A0 in enumerate(sites):
        right={}
        A=[{} for _ in charges]
        for dst in sorted(set.union(*(set(d) for d in A0))):
            parts=[(s, old[sub(dst,s)]@(d[dst]/4096)) for s,d in enumerate(A0) if dst in d]
            M=np.concatenate([a for _,a in parts])
            V,right[dst]=np.linalg.qr(M,mode='reduced')
            need(V.shape==M.shape and np.isfinite(V).all() and abs(V).max()<=1.01)
            N=np.rint(V*Q).astype(np.int64)
            m,n=N.shape
            need(m<=2048 and n<=192 and abs(N).max()<=Q)
            gram=int(abs(N.T@N).sum(axis=1).max())
            need(gram*10000<=10001*Q**2 and n<=192)
            gram_bound=max(gram_bound,gram)
            peak=max(peak,n)
            off=0
            for s,a in parts:
                A[s][dst]=N[off:off+len(a)].copy()
                off+=len(a)
        old=right
        sites[j]=A
    print('PASS Gram ratio <= 10001/10000, maximum block width',peak,flush=True)
    return sites

D=1<<45
C=1<<12
def rounded(a,b,large_right=False):
    """Q = 2^20; round a@b divided by Q using only int64."""
    x=b if large_right else a
    need(int(x.max())<=8*D and int(x.min())>=-8*D)
    lo=x&(Q-1)
    hi=x>>20
    if large_right:
        return (a@hi)+(((a@lo)+(Q//2))>>20)
    return (hi@b)+(((lo@b)+(Q//2))>>20)

def coefficient(i,j,wrap=False):
    x,y=divmod(i,Y)
    u,v=divmod(j,Y)
    dy=abs(y-v)
    if wrap:dy=min(dy,Y-dy)
    if abs(x-u)+dy==1:return -5
    if abs(x-u)==dy==1:return 1
    return 0

def contract(sites,wrap=False):
    L=len(sites)
    need(L==128 or (L==64 and not wrap))
    norm={(0,0):np.array([[D]],dtype=np.int64)}
    ener={}
    opened={}
    hop=diag=0
    for i,A in enumerate(sites):
        def sandwich(dest,env,left,right,z,delta=(0,0)):
            for dst,R in A[right].items():
                x=env.get(sub(dst,right))
                if x is None:continue
                bra=dst[0]+delta[0],dst[1]+delta[1]
                B=A[left].get(bra)
                if B is None:continue
                M=rounded(B.T,rounded(x,R),True)
                need(int(M.max())<=8*D and int(M.min())>=-8*D)
                if dst in dest: dest[dst]+=z*M
                else: dest[dst]=z*M
        def advance(env):
            out={}
            for s in range(4):sandwich(out,env,s,s,1)
            return out
        vnorm=advance(norm)
        vener=advance(ener)
        local={}
        sandwich(local,norm,3,3,40)
        op={}
        terms=(((0,1,1),(2,3,1)),((0,2,1),(1,3,-1)))
        for (j,spin),P in opened.items():
            w=coefficient(i,j,wrap)
            if w:
                if spin==0:
                    hop+=int(w==-5)
                    diag+=int(w==1)
                for l,r,z in terms[spin]:
                    sandwich(op,P,l,r,w*z)
        for dst,mat in op.items():
            diff=mat+mat.T
            if dst in local:local[dst]+=diff
            else:local[dst]=diff
        for dst,mat in local.items():
            mm=(mat+(C//2))>>12
            if dst in vener:vener[dst]+=mm
            else:vener[dst]=mm
        new={}
        for (j,spin),P in opened.items():
            if (wrap and i-j<2*Y-1) or (not wrap and i-j<=Y and j+Y<L):
                g=new[j,spin]={}
                for s,z in enumerate([1,-1,-1,1]):sandwich(g,P,s,s,z,charges[spin+1])
        if wrap or i+Y<L or (i+1)%Y:
            for spin in (0,1):
                g=new[i,spin]={}
                for l,r,z in terms[spin]:sandwich(g,norm,r,l,z if l==0 else -z,charges[spin+1])
        norm,ener,opened=vnorm,vener,new
        if (i+1)%32==0:print(i+1,'sites contracted',flush=True)
    need((hop,diag)==((252,248) if wrap else (7*(L//4)-4,6*(L//4-1))))
    p=56 if L==128 else 24
    return int(norm[p,p][0,0]),int(ener[p,p][0,0])

def check(n,h,wrap=False,L=128):
    need(L==128 or (L==64 and not wrap))
    g=F(10001,10000)
    # Worst-case operator errors for each sandwich, all partial strings,
    # and the running energy (scaled by 5/4096).
    eps=F(193,D)
    en=eh=F(0)
    for i in range(L):
        eh=4*eps+g*eh+F(96,D)+F(176 if wrap else 136,C)*(eps+g*en)
        en=4*eps+g*en
    need(F(n,D)>en and F(h,D)+eh<0)
    r=(F(h,D)+eh)*C/(5*L*(F(n,D)+en))
    print("Upper estimate in trillionths", -((-r*10**12)//1))
    if L==64:
        need(r < -F(79862,100000))
        print("PASS e(3/4) < -0.79862")
        return
    if wrap:
        need(r < -F(66761,100000))
        return
    need(r< -F(66260,100000))
    print("PASS e(7/8) < -0.66260")
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description="Verify the H15 strip trial at t'=-1/5")
    parser.add_argument('--input',type=Path,default=FOLDER/'source.npz')
    parser.add_argument('--width4',action='store_true',help='Include the periodic bonds around a circumference of four')
    args=parser.parse_args()
    sites,_,_=readtrial(args.input)
    check(*contract(balance(sites),args.width4),args.width4)
