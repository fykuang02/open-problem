"""Read the three original H19L data files only. No dependence on upstream code."""
from pathlib import Path
import os
for key in ('MKL_NUM_THREADS','NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import lzma,sys,json,struct,hashlib,math
from fractions import Fraction as F
from collections import Counter,defaultdict
import numpy as np
here=Path(__file__).resolve().parent
root=Path(os.environ.get('H19_SOURCE',here.parent/'external10485'))
def req(x):
    if not x:raise ArithmeticError('H19L input')
def parse(tag):
    f='certs/loc_'+tag+'.h19l.xz'
    z=(root/f).read_bytes()
    sha=hashlib.sha1(b'blob '+str(len(z)).encode()+b'\0'+z).hexdigest()
    req(sha=={'lo':'51b89f06714185948eb1dd95a3747375d3fae658',
              'pk':'4f533f710e80dc5dae06da2d0cb886b2ad55c77f',
              'hi':'b89aa86c1ea32fead4bc929ff200c0a7c2579ae4'}[tag])
    raw=lzma.decompress(z)
    i=0
    def read(fmt):
        nonlocal i
        v=struct.unpack_from('<'+fmt,raw,i)
        i+=struct.calcsize('<'+fmt)
        return v
    def I():return read('i')[0]
    def rat():return F(*read('2q'))
    def arr(n,t):
        nonlocal i
        a=np.frombuffer(raw,dtype='<'+t,count=n,offset=i)
        i+=a.nbytes
        return a
    def poly():
        terms=[]
        for k in range(I()):
            c,e,x,y,m=read('qibbi')
            req(0<=m<=5 and 0<=e<=20)
            terms.append((c,e,(x,y),tuple(read('4b') for _ in range(m))))
        return tuple(terms)
    def gs(n):
        if not n:return None
        r=I();req(0<=r<=n)
        return arr(n*r,'f8').reshape(n,r),arr(n*(n-1)//2,'f8')
    def gram(n):
        r,e=read('2i')
        req(0<=r<=n)
        return e,arr(n*r,'i4').reshape(n,r)
    req(read('6q')==(0x4831394c,1,8,1,7,8))
    K,J,b=read('3i')
    req(K==8 and J==5 and b==5)
    nodes=[rat() for i0 in range(K)]
    req(nodes==sorted(set(nodes)) and nodes[0]==-1 and nodes[-1]==1)
    w=arr(K,'f8')
    blocks=[]
    for _ in range(b):
        h=tuple(read('2i') for z0 in range(I()))
        p,g=read('2i')
        req(0<=g<=p<=1024)
        blocks.append((h,tuple(poly() for a in range(p)),tuple(poly() for a in range(g))))
    ng,ne=read('2i')
    Z=[[[[gs(len(q)) for s in (0,1)] for h,o,q in blocks] for j in nodes] for k in range(ng)]
    E=[]
    for k in range(ne):
        a,z=read('ii')
        mu,nu,lam,fill,claim=(rat() for _ in range(5))
        grams=[[[gram(len(o)) for s in (0,1)] for h,o,q in blocks] for j in nodes]
        E.append((a,z,mu,nu,lam,fill,claim,grams))
    req(i==len(raw))
    return nodes,w,blocks,Z,E
if __name__=='__main__':
    for t in sys.argv[1:] or ('lo','pk','hi'):
        s,w,B,Z,E=parse(t)
        print(t,s,w,flush=True)
        for h,o,q in B:
            print(h,len(o),len(q),'lens',Counter(len(p) for p in o),'deg',Counter(len(a[3]) for p in o for a in p),'scales',Counter(a[1] for p in o for a in p),'gterms',sum(map(len,q)),flush=True)
        for a,z,m,n,u,v,b,grams in E:
            print(a,z,m,n,'energy weight %.6f'%u,'max b %.7f'%float(b-F('.731892')*u),'exps',min(e for cols in grams for row in cols for e,y in row),max(e for cols in grams for row in cols for e,y in row),flush=True)
