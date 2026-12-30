"""Single-thread shell elimination. External numerical order from #13270.
Run with python -I -B recompute.py [--all]. No external code imports.
"""
import os
for var in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[var]='1'
import sys,itertools as it,math,hashlib,time,json
from pathlib import Path
from numba import njit
import numpy as np
from numpy import uint64 as U

here=Path(__file__).resolve().parent
order=[13,20,16,0,5,10,37,30,14,25,32,63,22,36,19,51,1,64,23,71,70,35,6,18,103,102,3,78,101,34,29,33,57,17,2,26,79,8,9,24,12,56,21,4,38,40,11,31,7,15,27,69,76,39,65,80,72,68,44,85,73,28,100,62,99,87,93,84,58,81,42,48,75,54,92,59,47,55,91,67,83,95,97,46,74,60,53,50,86,49,82,66,94,41,45,52,43,96,88,90,98,61,77,89]
P=1703502150000;D=2**40
m31=U(2**31-1);m62=U(2**62-1);u63=U(2**63)
def check(s):
    if not s:raise ArithmeticError("Mismatch")
@njit(inline='always')
def product(a,b):
    al=a&m31;ah=a>>U(31)
    bl=b&m31;bh=b>>U(31)
    mid=al*bh+ah*bl
    low=al*bl+((mid&m31)<<U(31))
    return ah*bh+(mid>>U(31))+(low>>U(62)),low&m62
@njit(inline='always')
def mul(a,b,j,c,d,k):
    lo,_=product(a,c);hi,r=product(b,d)
    # Leading bit of the exact upper product, after shifting 62.
    carry=U(hi>=u63)
    plus=U((r!=0)or((hi&carry)!=0))
    lo=lo>>carry
    hi=(hi>>carry)+plus
    exponent=j+k+62+int(carry)
    if hi>=u63:
        lo=lo>>U(1)
        hi=(hi+U(1))>>U(1)
        exponent+=1
    return lo,hi,exponent
@njit(inline='always')
def add(a,b,j,c,d,k):
    if k>j:a,b,j,c,d,k=c,d,k,a,b,j
    t=U(j-k)
    if t>=U(64):
        hi=b+U(1)
    else:
        a+=c>>t
        hi=b+(d>>t)+U(((d>>t)<<t)!=d)
    if hi>=u63:
        a=a>>U(1)
        hi=(hi>>U(1))+(hi&U(1))
        j+=1
    return a,hi,j
@njit
def eliminate(start,layout,addr,lo,hi,ex):
    for step in range(len(layout)):
        begin,n,arity=layout[step]
        pos=start[step]
        for s in range(begin,begin+n):
            i,j=addr[pos],addr[pos+1]
            pos+=2
            a,b,t=lo[i],hi[i],int(ex[i])
            c,d,u=lo[j],hi[j],int(ex[j])
            for z in range(arity-1):
                i,j=addr[pos],addr[pos+1]
                pos+=2
                a,b,t=mul(a,b,t,lo[i],hi[i],int(ex[i]))
                c,d,u=mul(c,d,u,lo[j],hi[j],int(ex[j]))
            lo[s],hi[s],ex[s]=add(a,b,t,c,d,u)
def fn(a,b):
    x=2**62;y=x;e=-62
    for p in [P]*a+[D]*b:
        u=x*(p<<22);v=y*(p<<22)
        t=v.bit_length()-63
        x,y,e=u>>t,-(-v>>t),e+t-22
        if y>=2**63:x,y,e=x//2,(y+1)//2,e+1
    return x,y,e
def sm(x,y):
    a,b,e=x
    c,d,f=y
    if e<f:return sm(y,x)
    a+=c>>(e-f)
    b-=(-d)>>(e-f)
    if b>=2**63:return a//2,(b+1)//2,e+1
    return a,b,e
def shell(k):
    return sorted((x,y,z) for x,y,z in it.product(range(-k,k+1),repeat=3)if abs(x)+abs(y)+abs(z)==k)
def neighbors(x):
    for i in range(3):
        for d in (-1,1):
            yield tuple(t+(i==j)*d for j,t in enumerate(x))
def links(x,Y):return sorted(Y.index(z)for z in neighbors(x)if z in Y)
def plan(mode):
    S=shell(2);Y=shell(3)+shell(4)
    check(sorted(order)==list(range(104)))
    pins=[links(x,S)for x in Y]
    stars=[links(x,Y)for x in shell(5)]
    edges=[(i,j)for i,x in enumerate(Y)for j in links(x,Y)if j>i]
    check((sum(map(len,pins)),sum(map(len,stars)),len(edges))==(78,246,150))
    factors=[];base=[];cur=0
    def include(axes,entries=None):
        nonlocal cur
        factors.append((tuple(axes),cur))
        if entries is not None:
            check(cur==len(base) and len(entries)==1<<len(axes));base.extend(entries)
        cur+=1<<len(axes)
    for i in range(len(Y)):include((i,),[fn(0,0)]*2)
    for st in stars:
        d=len(st)
        r=mode*(6-d)
        def value(t):return sm(fn(d-t+r,t),fn(t,d-t+r))
        include(st,[value(t.bit_count())for t in range(1<<d)])
    for edge in edges:include(edge,[fn(1,0),fn(0,1),fn(0,1),fn(1,0)])
    maps=[];steps=[];starts=[];ctr=0
    for i in order:
        use=[a for a in factors if i in a[0]]
        factors=[a for a in factors if i not in a[0]]
        rest=sorted(set().union(*(a for a,_ in use))-{i})
        d=1<<len(rest)
        check(d<=2**17)
        ind=np.arange(2*d,dtype=np.int32)
        cols=[i]+rest
        proj=np.empty((2*d,len(use)),dtype=np.int32)
        for j,(scope,offset)in enumerate(use):
            proj[:,j]=offset+sum(((ind>>cols.index(v))&1)<<t for t,v in enumerate(scope))
            check(proj[:,j].min()>=offset and proj[:,j].max()<offset+(1<<len(scope))<=cur)
        maps.append(proj.reshape(d,2,-1).transpose(0,2,1).ravel())
        starts.append(ctr);ctr+=proj.size
        steps.append([cur,d,len(use)])
        include(rest)
    check(factors==[((),cur-1)])
    out=(np.empty(cur,dtype=U),np.empty(cur,dtype=U),np.empty(cur,dtype=np.int32))
    for i,col in enumerate(zip(*base)):out[i][:len(base)]=col
    print('mode',mode,'elements',cur,'index count',ctr,flush=True)
    return (np.array(starts),np.array(steps),np.concatenate(maps),*out),pins
def inputs(word,pins):
    for mask in pins:
        d=len(mask)
        n=sum((word>>j)&1 for j in mask)
        yield fn(d-n,n)
        yield fn(n,d-n)
def test():
    @njit
    def pair(x,y,e,u,v,f):
        return product(x,u),mul(x,y,e,u,v,f),add(x,y,e,u,v,f)
    t=[2**62,2**62+2,2**62+2**31,2**63-1,2**63-2,2**62+2**60+34567]
    for x,y in it.product(t,repeat=2):
        for f in [-1024,-64,-62,-1,0,1,62,63,64,89]:
            p,r,s=pair(U(x-2),U(x),0,U(y-2),U(y),f)
            check(p==divmod((x-2)*(y-2),1<<62))
            d=(x*y).bit_length()-63
            a=((x-2)*(y-2))>>d;b=-((-x*y)>>d)
            if b>=2**63:a,b,d=a//2,(b+1)//2,d+1
            check(r==(a,b,f+d))
            check(s==sm((x-2,x,0),(y-2,y,f)))
    print('gate tests',len(t)**2*10,flush=True)
def solve(mode,full):
    plan0,pins=plan(mode)
    lo,hi,ex=plan0[-3:]
    target=here/f'recomputed-{mode}.txt'
    rows=(here/f'he-shell-mass{mode}.txt.data').read_text().splitlines()
    completed=target.read_text().splitlines() if target.exists() else []
    check(len(rows)==6456 and rows[:len(completed)]==completed)
    start=len(completed) if full else 0
    t0=time.perf_counter()
    log=[]
    for i in (range(start,len(rows)) if full else [0,1,1250,3200,5000,6455]):
        s=rows[i];word=int(s.split()[0])
        for vals,col in zip((lo,hi,ex),zip(*inputs(word,pins))):vals[:208]=col
        eliminate(*plan0)
        line=f'{word} {lo[-1]} {hi[-1]} {ex[-1]}'
        if line!=s:raise ArithmeticError((i,s,line))
        log.append(line)
        if not full or i%32==31 or i==len(rows)-1:
            if full:
                with target.open('a',encoding='ascii',newline='\n')as g:g.write('\n'.join(log)+'\n')
                log.clear()
            dt=time.perf_counter()-t0
            print(mode,'row',i+1,'seconds',round(dt,3),flush=True)
    if full:
        check(target.read_bytes()==(here/f'he-shell-mass{mode}.txt.data').read_bytes())
        print('complete',mode,hashlib.sha256(target.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    test()
    for mode in (0,1):solve(mode,'--all' in sys.argv)
