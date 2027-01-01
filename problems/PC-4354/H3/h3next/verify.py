#!/usr/bin/env python3
"""Exact scalar checks for H3 and the long-wavelength pair measure, not a PSD solver."""
from fractions import Fraction as F
from math import isqrt
import hashlib,json,sys
from pathlib import Path

def require(test,why):
    if not test:raise ArithmeticError(why)
rho=F(7,8)
mu0=F(1041466727786596844,576460752303423488)
low=-F(162613,200000)
upper={rho:-F('0.731892'),F(1):-F('0.480223122'),F(3,4):-F('0.868677209')}
SHA=['8ab2cbb2e6c0280c51532e68d5f240b93cc594602b7d9c6918bc42845a912f47',
     'e6937ed43b8b23b288102cc2b6ee3c73c8918b0b8fd2b0c6bbbc48b6a505910d']
def load(path,j):
    b=Path(path).read_bytes()
    require(hashlib.sha256(b).hexdigest()==SHA[j],'pinned coefficients')
    z=json.loads(b)
    require(z['U']==8,'Hubbard U')
    r=[]
    for fam in z['families']:
        for a,h,lam,p in fam:
            require(F(lam)>0 and F(a)<F(h) and len(p)==3,'input interval')
            r.append((F(a),F(h),F(lam),[(F(c),F(nu)) for c,nu in p]))
    require(len(r)==[7,15][j],'family count')
    return r
def restrict(A,B,co,x,y):
    p,q=(x-A)/(B-A),(y-A)/(B-A)
    return (1-p)*(1-q)*co[0]+(p+q-2*p*q)*co[1]+p*q*co[2]
def coefficients(row,a,b,t):
    # For d = n - rho as the independent variable. Return three
    # Bernstein coefficients, each of the form h + k*d.
    A,B,lam,v=row
    require(A<=a<b<=B and lam>0,'validity of selected row')
    c,nu=zip(*v)
    return [((upper[t]-(t-rho)*(x+y)/2-restrict(A,B,c,x,y))/lam,
             ((x+y)/2-restrict(A,B,nu,x,y))/lam)
            for x,y in ((a,a),(a,b),(b,b))]
def qmax(co):
    # Exact maximum on [0,1]. Interior stationary point only if
    # rising at 0 and falling at 1.
    u,v,w=co
    if v>max(u,w):
        return u+(v-u)**2/(2*v-u-w)
    return max(u,w)
def window(lo,hi):
    require(0<lo<=hi<1,'target densities')
    def line(n,t):
        return (low+mu0*(n-rho)-upper[t])/(n-t)
    # One-sided slope bounds are fractional linear, without poles.
    a=max(min(line(n,t) for n in (lo,hi)) for t in upper if t<lo)
    b=min(max(line(n,t) for n in (lo,hi)) for t in upper if t>hi)
    require(a<b<4,'field window')
    return a,b
def split(rows,lo,hi):
    # Include all trial intersections. Erring by too few splits would
    # weaken bounds but cannot give a false certificate.
    pts={lo,hi}
    pts.update(x for a,b,L,p in rows for x in (a,b) if lo<x<hi)
    for t in upper:
        for u in upper:
            if u>=t:continue
            x=(upper[t]-upper[u])/(t-u)
            if lo<x<hi:pts.add(x)
    pts=sorted(pts)
    require(pts[0]==lo and pts[-1]==hi,'cover')
    return list(zip(pts,pts[1:]))
def trial(a,b):
    return min(upper,key=lambda t:upper[t]-(t-rho)*(a+b)/2)
def fixed(rows,lo,hi,threshold,verbose=False):
    lo,hi,target=map(F,(lo,hi,threshold))
    left,right=window(lo,hi)
    out=[]
    for a,b in split(rows,left,right):
        t=trial(a,b)
        options=[]
        for i,row in enumerate(rows):
            if not row[0]<=a<b<=row[1]:continue
            z=coefficients(row,a,b,t)
            peak=max(qmax([h+k*(n-rho) for h,k in z]) for n in (lo,hi))
            options.append((peak,i))
        require(options,'uncovered field')
        h,i=min(options)
        out.append((max(F(0),h),a,b,i,t))
    top,a,b,i,t=max(out)
    if verbose:
        print('n in [%s,%s], A < %s, %d pieces, worst row %d field [%s,%s] trial %s'%(lo,hi,threshold,len(out),i,a,b,t))
    require(target>0 and 8*top**2<target**2,'amplitude at fixed density')
    return top
def lines(rows,a,b):
    t=trial(a,b)
    return [coefficients(v,a,b,t) for v in rows if v[0]<=a<b<=v[1]]
def half(z,side):
    # d = side*u with u >= 0. Each row is dominated by its
    # largest constant plus its largest signed slope times u.
    h=[(max(c for c,k in row), max(side*k for c,k in row)) for row in z]
    require(h,'empty cell')
    end=rho if side<0 else 1-rho
    pts={F(0),end}
    for i,(c,k) in enumerate(h):
        for e,v in h[:i]:
            if v==k:continue
            u=(e-c)/(k-v)
            if 0<u<end:pts.add(u)
    # Between consecutive intersections the minimum is affine.
    # Squaring its positive part gives a convex function.
    return [(u,8*max(F(0),min(c+k*u for c,k in h))**2) for u in sorted(pts)]
def test(rows,a,b,cap):
    z=lines(rows,a,b)
    neg=half(z,-1)
    pos=half(z,1)
    if max(neg[0][1],pos[0][1])>=cap:return None
    lower=max((v-cap)/u for u,v in pos if u)
    higher=min((cap-v)/u for u,v in neg if u)
    if lower>=higher:return None
    # Dyadic slope witness. Recheck both parts independently.
    q=1
    while True:
        s=F(int((q*lower).__floor__())+1,q)
        if s<higher:break
        q*=2
    worst=max(v-side*s*u for side,g in ((-1,neg),(1,pos)) for u,v in g)
    require(worst<cap,'affine bound')
    return s,worst
def collective(rows,target,save=None):
    cap=F(target)**2
    require(F(target)>0,'positive threshold')
    todo=split(rows,*window(rho,rho))
    out=[]
    while todo:
        a,b=todo.pop()
        pair=test(rows,a,b,cap)
        if pair is None:
            require((b-a)>F(1,2**30),('target unresolved',a,b))
            m=(a+b)/2
            todo.extend([(a,m),(m,b)])
        else:out.append((a,b,*pair))
    out.sort()
    lo,hi=window(rho,rho)
    require(out[0][0]==lo and out[-1][1]==hi and all(x[1]==y[0] for x,y in zip(out,out[1:])),'closed cover')
    print('collective amplitude <',target,'using',len(out),'cells on',lo,hi)
    if save:
        Path(save).write_text(json.dumps([[str(a),str(b),str(s)] for a,b,s,w in out],indent=1)+'\n',encoding='ascii')
    return out
def run(x,y,path=None):
    new=load(x,0)
    old=load(y,1)
    print('pinned coefficient tables: %d + %d intervals'%(len(new),len(old)))
    fixed(new,rho,rho,'0.218818897',True)
    for a,b,v in [('0.86','0.92','0.2300'),('0.8733','0.92','0.2200'),('0.875','0.92','0.218818897'),
                  ('0.88','0.92','0.21553'),('0.89','0.92','0.21237'),('0.90','0.92','0.21038'),
                  ('0.91','0.92','0.20938')]:
        fixed(new+[old[4]],a,b,v,True)
    collective(new+old,'0.22371',path)
    critical=(F('0.22')**2-F('0.218818897')**2)/F('0.515')
    require(critical>F('0.00100638')>F('0.06344')**2/4,'coexistence interval')
    print('At collective amplitude >= 0.22 the coexistence width exceeds 0.06344.')
if __name__=='__main__':
    if len(sys.argv) not in (3,4):raise SystemExit('usage: verify.py LINES_7079 LINES_5902 [save.json]')
    run(*sys.argv[1:])
