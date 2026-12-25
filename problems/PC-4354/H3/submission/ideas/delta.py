"""Verify additional onsite Gram factors for the middle H03 chemical-potential cell."""
from pathlib import Path
import sys,json,argparse
from fractions import Fraction as Q
from collections import Counter
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'algebra'))
from verify import load,need,Canon,product,adj,act,code
from factors import transform
D=2**21
N=100000

def zrows():
    for x in range(3):
        for y in range(x+1):
            u=code(x,y,0,1)
            a=code(x,y,0,2)
            b=code(x,y,1,2)
            v=code(x,y,1,3)
            yield from [(u,),(u,b),(v,),(a,v)]

def chunks(x):
    # Signed integers in three balanced or unsigned pieces.
    need(x.dtype==np.int64 and np.max(x)<2**62 and np.min(x)>-2**62)
    out=[]
    for _ in range(2):
        out.append(np.ascontiguousarray(x%(1<<21)))
        x=x>>21
    out.append(np.ascontiguousarray(x))
    return out

def dot(A,B):
    # Original U rows have at most 514 entries each below 2^29 in absolute value.
    # All products here use a factor below 2^21. Absolute partial sums <2^60.
    need(A.dtype==np.int64 and B.dtype==np.int64 and A.shape[1]==B.shape[1]<=514)
    need(np.max(A)<2**29 and np.min(A)>-2**29 and np.max(B)<2**21 and np.min(B)>-2**21)
    return (A@np.ascontiguousarray(B.T)).astype(object)

def products(A,X,shape):
    U=np.asarray(A,dtype=np.int64)
    need(len(X)==24 and all(len(r)==U.shape[1] for r in X))
    need(all(type(v) is int and -2**62<v<2**62 for r in X for v in r))
    Xp=chunks(np.asarray(X,dtype=np.int64))
    for h in range(8):
        Yp=chunks(np.asarray([transform(r,shape,h) for r in X],dtype=np.int64))
        C=sum(dot(U,y)<<(21*i) for i,y in enumerate(Yp))
        G=sum(dot(x,y)<<(21*(i+k)) for i,y in enumerate(Yp) for k,x in enumerate(Xp))
        yield np.vstack((C*(2*D),G))

def tables(data,canon):
    words=[tuple(code(*z) for z in w) for w in data['rows'][:428]]
    extra=list(zrows())
    left=[adj(w) for w in words+extra]
    entries=[]
    for h in range(8):
        right=[act(h,w) for w in extra]
        for a,(l,s) in enumerate(left):
            for b,(r,t) in enumerate(right):
                v,c=product(l,r)
                if c:
                    key,g=canon(v)
                    if g:entries.append((h,a,b,key,g*s*t*c))
    return entries

def correction(data,canon,entries,j,matrices):
    need(type(j) is int and 0<=j<=N and len(matrices)==2)
    dots=[]
    for k,side in enumerate(('lo','hi')):
        dots.append(list(products(data['U'][1,side],matrices[k],data['shape'][1,side])))
    total=Counter()
    for h,a,b,key,sg in entries:
        # Subtract the added terms from the original positive Gram sum.
        z=j*int(dots[0][h][a,b])+(N-j)*int(dots[1][h][a,b])
        total[key]-=sg*z
    tab=Counter()
    def expand(u,c):
        for i,z in enumerate(u):
            if z%4==0:
                expand(u[:i]+u[i+1:],c)
                expand(u[:i]+(z+2,)+u[i+1:],-c)
                return
        k,s=canon(u)
        if s:tab[k]+=s*c
    for key,z in total.items():
        if z:expand(key,z)
    direct=[]
    for w in [(),(4226,),(4225,4485),(4227,4481),(4226,4230)]:
        v,sg=canon(w)
        need(sg in (-1,1))
        direct.append(sg*tab.pop(v,0))
    a,b,c,d,f=direct
    error=sum(abs(v) for v in tab.values())+abs(d+f)
    return dict(u5=j,terminal=[a-error,b,c,d,-d],denominator=N*D**2,error=error)

def run(src):
    data=load(src)
    canon=Canon()
    entries=tables(data,canon)
    additions=[]
    for j,m in json.loads((HERE/'corrections.json').read_bytes()):
        r=correction(data,canon,entries,j,m)
        additions.append(r)
        print('Verified correction at u =', Q(j,N),'residual numerator',r['error'],flush=True)
    need([r['u5'] for r in additions]==sorted({r['u5'] for r in additions}))
    return additions

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,nargs='?',default=HERE.parent/'upstream'/'H03-Solution.lean')
    parser.add_argument('--export',type=Path)
    args=parser.parse_args()
    path=args.source
    if path.is_dir():path=path/'H03-Solution.lean'
    out=run(path)
    if args.export:
        with args.export.open('x') as f:
            json.dump(out,f,indent=2)
            f.write('\n')
    else:
        need(out==json.loads((HERE/'drows.json').read_bytes()))
        print('PASS all onsite corrections verified')
