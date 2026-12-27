"""Turn rational full-current bounds into transfer and spectral-window certificates."""
import os
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
import sys,warnings
from pathlib import Path
from math import factorial
from fractions import Fraction as F
from scipy.optimize import linprog, OptimizeWarning
import numpy as np

def read(path):
    data={}
    for row in Path(path).read_text().splitlines():
        if not row.startswith('s '):continue
        _,s,_,a,b,*tail=row.split()
        s,a,b=map(F,(s,a,b))
        l,u=data.get(s,(F(0),F(1,8)))
        data[s]=max(l,a),min(u,b)
        assert data[s][0]<=data[s][1]
    return dict(sorted(data.items()))

def gamma():
    # Odd/even Taylor polynomials enclose exp(-x) throughout [0,64].
    a=sum(F(3*1024*(-64)**k,(3*k+5)*factorial(k)) for k in range(300))
    b=a+F(3*1024*64**300,905*factorial(300))+F(65,2**64)
    assert F(90274529,10**8)<a<b<F(90274530,10**8)
    return a,b

def cube(x):
    a,b=0,10**18
    while b-a>1:
        m=(a+b)//2
        if m**3*x.denominator<=x.numerator*10**54:a=m
        else:b=m
    return F(a,10**18),F(b,10**18)

def box(a,b):
    def render(x):return str(x//10**7)+'.'+str(x%10**7).zfill(7)
    return '['+render(a*10**7//1)+', '+render(-((-b)*10**7//1))+']'

def poly(factors):
    p=[F(1)]
    for a,b in factors:
        q=[F(0)]*(len(p)+1)
        for j,x in enumerate(p):q[j]+=x*a;q[j+1]+=x*b
        p=q
    return p
def rows(a,ss):
    # x=lambda^2/(lambda^2+a^2). Common denominator has all coefficients positive.
    edges=sorted(set([F(0),F(1)] + [F(i,32) for i in range(1,32)]
                     + [F(i,2**k) for i in (1,3) for k in range(6,14)]
                     + [1-F(i,2**k) for i in (1,3) for k in range(6,14)]))
    for l,r in zip(edges,edges[1:]):
        ds=[tuple(s*s*(1-y)+a*a*y for y in (l,r)) for s in ss]
        den=poly(ds)
        nums=[poly(ds[:i]+[(s*s*(1-l),s*s*(1-r))]+ds[i+1:]) for i,s in enumerate(ss)]
        for j,q in enumerate(den):
            assert q>0
            yield int(r<=F(1,2)),[u[j]/q for u in nums]
def optimize(a,data,direction):
    # Minimize a majorant of direction times the indicator, direction = 1 or -1.
    rr=list(rows(a,list(data)))
    z=np.array([[float(v) for v in u] for _,u in rr])
    rhs=np.array([p for p,_ in rr])
    obj=[1/8]+[float(v) for _,v in data.values()]+[-float(v) for v,_ in data.values()]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', OptimizeWarning)
        ans=linprog(obj,A_ub=np.column_stack((-np.ones(len(rr)),-z,z)),b_ub=-direction*rhs,
                    bounds=[(None,None)]+[(0,None)]*(2*len(data)),method='highs',
                    options={'threads':1,'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    assert ans.success
    n=len(data)
    co=[F(round(float(q)*10**10),10**10) for q in ans.x[1:n+1]-ans.x[n+1:]]
    intercept=max(direction*p-sum(c*x for c,x in zip(co,u)) for p,u in rr)
    value=intercept/8+sum(c*(v if c>0 else l) for c,(l,v) in zip(co,data.values()))
    return direction*value
def report(data):
    gl,gu=gamma()
    print('s       m(s)                     I(s)                     2 I(s) / Gamma(5/3)')
    for s,(lo,hi) in data.items():
        l,u=cube(s)
        x,y=lo/(s*u),hi/(s*l)
        print(str(s).ljust(7),box(lo,hi),box(x,y),box(2*x/gu,2*y/gl))
    for a in (F(1,16),F(1,8),F(1,4),F(3,8),F(1,2),F(3,4),F(1)):
        x=max(F(0),optimize(a,data,-1));y=min(F(1,8),optimize(a,data,1))
        assert x<=y
        l,u=cube(a)
        print('a',str(a).ljust(5),'N(a)',box(x,y),'N(a)/a^(4/3)',box(x/(a*u),y/(a*l)))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    report(read(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('output.txt')))
