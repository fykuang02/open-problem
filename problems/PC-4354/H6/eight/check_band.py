"""Exact positivity over the full band and real frequency axis."""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import comb
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'submission'))
from verify_envelope import (add,mul,times,cheb,band,u,x,e,y,bernstein,covers)
from full_data import (MIXED,DRESSED,NULL,ALPHA,BETA,SCALE,Z,TAU,U,V,W,H,T,R2,BOUND8,BOUND6)

def auxiliary_polynomial():
    # Force the central, axial-two and diagonal entries to vanish.
    # These are displacements in the two diagonal walk coordinates.
    c=[0,0,0]+list(NULL)
    basis=[cheb([0]*i+[1],0) for i in range(3)]
    def row(j,p):
        r,s=[(0,0),(1,1),(1,0)][j]
        return sum(v*F(comb(i,i//2+r)*comb(i,i//2+s),4**i) for (i,_),v in p.items())
    a=cheb(c,0)
    matrix=[[row(j,p) for p in basis]+[-row(j,a)] for j in (0,1,2)]
    for i in range(3):
        scale=matrix[i][i]
        matrix[i]=[v/scale for v in matrix[i]]
        for k in range(3):
            if k!=i:
                matrix[k]=[v-matrix[k][i]*w for v,w in zip(matrix[k],matrix[i])]
    c[:3]=[r[-1] for r in matrix]
    p=cheb(c,0)
    if any(row(j,p) for j in (0,1,2)):
        raise ArithmeticError('Auxiliary polynomial mismatch')
    return p

def verify_cancellation(p):
    # Independent check by counting ordinary square-lattice walks.
    from collections import defaultdict
    sites={(0,0):1}
    values=[F(0)]*3
    if any(j or i%2 for i,j in p):raise ArithmeticError('Unexpected power')
    for k in range(1+max(i for i,j in p)):
        for r,site in enumerate([(0,0),(2,0),(1,1)]):
            values[r]+=F(p.get((k,0),0),4**k)*sites.get(site,0)
        tmp=defaultdict(int)
        for (i,j),n in sites.items():
            for a,b in [(1,0),(-1,0),(0,1),(0,-1)]:
                tmp[i+a,j+b]+=n
        sites=tmp
    if any(values):raise ArithmeticError('Nonzero lattice entry')
    print('Central, axial-two and diagonal coefficients vanish exactly.')

def build():
    k,p,q,r,b,delta,m,s,ell=Z
    a,v,w,h=cheb(U,0),cheb(V,1),cheb(W,0),cheb(H,1)
    h=add(h,times(r-band(mul(e,h)),u))
    if band(mul(e,h))!=r:
        raise ArithmeticError("R coefficient")
    path=add(times(F(1,8),e,e,e,e),times(-1,e,e),times(F(-1,2)))
    G=add(a,mul(v,x),times(1,w,add(mul(x,x),times(-1))),times(1,h,x,y),
          times(F(b,2),y,y),times(R2,path,y,y),times(1,auxiliary_polynomial(),y,y))
    z=mul(add(e,times(4,x)),y)
    F0=add(times(SCALE-k+4*ell-3*TAU,e),times(-p-4*ell,e,x,x),times(q,x),
           times(-m,e,e,x),times(-s,e,e,e),times(TAU,x,y),times(-T,e,y,y),times(-ALPHA,e,e,z),times(-BETA,e,x,z),
           times(-DRESSED,e,e,e,x,x),times(-MIXED,e,e,x,y))
    if any((i+j)%2 for i,j in G) or any((i+j)%2==0 for i,j in F0):
        raise ArithmeticError("Parity")
    verify_cancellation(auxiliary_polynomial())
    return add(G,times(-1,F0)),(band(a)+2*b+BOUND8+BOUND6)/SCALE

def check():
    f,value=build()
    print('Candidate rational coefficient',value,'approximately',float(value),flush=True)
    transformed={}
    for (i,j),v in f.items():
        if j>4:raise ArithmeticError('Unexpected degree')
        for k in range(i+1):
            key=k,j
            transformed[key]=transformed.get(key,0)+v*comb(i,k)*2**k*(-1)**(i-k)
    for sign in (-1,1):
        for tail in (False,True):
            p={(i,4-j if tail else j):v*sign**j for (i,j),v in transformed.items()}
            leaves,depth=covers(bernstein(p))
            print('Sign',sign,'reciprocal',tail,'leaves',leaves,'depth',depth,flush=True)
    if not F(7,5)<value<F(312950050327526123661,214748364800000000000):
        raise ArithmeticError('Claimed bound not reached')
    if not value<F(29,20):raise ArithmeticError('Target 29/20 missed')
    # Machin's identity with rational alternating-series enclosures.
    def bounds(d):
        lo=sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(20))
        return lo,lo+F(1,41*d**41)
    a,b=bounds(5)
    c,d=bounds(239)
    lo,hi=16*a-4*d,16*b-4*c
    if lo<=F(314,100) or lo*value**2<=F(28,5) or 4/lo>=F(1274,1000):
        raise ArithmeticError("Pi or angular bound")
    print('Band certificate verified. Radial coefficient strictly below 29/20.')
    def show(label,u,v):
        n=10**12
        print(label,'strictly between',u*n//1,'and',v*n//1+1,'in units of 1e-12')
    show('Threshold',lo*value/16,hi*value/16)
    show('Exponent at T=1/4',1/(hi*value),1/(lo*value))
    show('Target 4/pi',4/hi,4/lo)
    return value

if __name__=='__main__':
    check()
