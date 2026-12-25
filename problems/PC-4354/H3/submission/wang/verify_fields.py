"""Check the additional field-dependent scalar bounds from H3 endpoints.
The saved integer norm/energy are an input here. Verify them with verify34.py.
The six official endpoint rows must be checked with the parent verifier.
"""
from fractions import Fraction as F
from pathlib import Path
from math import comb
import json
ROOT=Path(__file__).resolve().parent

def need(ok):
    if not ok:raise ArithmeticError('H3 field interpolation')

def neel():
    M=F(7,2)
    z0=1-M*M/36
    def moment(n):
        return sum(comb(n,k)*z0**(n-k)*F(-1,36)**k*comb(2*k,k)**2 for k in range(n+1))
    z=F(1)
    b=F(1,2)
    for j in range(1,21):
        z-=b*moment(j)
        b*=F(2*j-1,2*j+2)
    z-=b*z0**21/(1-z0)
    upper=2+M*M/8-6*z
    need(upper<-F(465,1000))
    print('Half-filled Slater energy upper in millionths',int(-(-upper*10**6//1)))

def trial():
    rec=json.loads((ROOT/'trial34.json').read_bytes())
    nu,h=int(rec['norm']),int(rec['energy'])
    need(0<nu and 10**9*h < -858591473*64*nu)
    print('Trial input at n=3/4 gives e < -858591473/10^9, subject to verify34.py')

def run():
    neel()
    trial()
    rows=json.loads((ROOT.parent/'endpoints.json').read_bytes())
    need(len(rows)==6)
    T=F(8159335,10**8)
    small=F(8131727,10**8)
    need(8*small**2<F(23,100)**2)
    u=F(721344,10**6)
    a,b,c=F(858591473,10**9),u,F(465,1000)
    m1,m2=8*(a-b),8*(b-c)
    need(1<m1<m2<F(9,4))
    caps=[lambda x:a-x/8, lambda x:b, lambda x:c+x/8]
    print('Switching fields',m1,m2)
    for j,low,high in [(0,-64,16),(1,16,36),(2,36,152)]:
        A,B=F(low,16),F(high,16)
        r,s=rows[2*j:2*j+2]
        for i,w in enumerate((r,s)):
            need(w['digit']==i and w['cell']==j and w['mu16']==[low,high] and w['L']==high-low)
            a0,b0,c0,d0,e0=w['centered']
            need(c0>0 and d0==-e0>=0)
        need(r['Res']==s['Res'])
        def K(w,x,cap,t):
            a0,b0,c0,d0,e0=w['centered']
            return a0+F(7,16)*b0+c0*t+F(d0,8)*cap(x)
        # In hfin, K1 has coefficient 16*mu-low and K2 has coefficient high-16*mu.
        def gap(x,cap,t=T):
            return (16*x-low)*K(r,x,cap,t)+(high-16*x)*K(s,x,cap,t)-r['Res']
        edges=sorted({A,B}|{m for m in [m1,m2] if A<m<B})
        for p,q in zip(edges,edges[1:]):
            center=(p+q)/2
            cap=max(caps,key=lambda f:f(center))
            u,v,w=gap(p,cap),gap(q,cap),gap(center,cap)
            coeff=[u,2*w-(u+v)/2,v]
            need(min(coeff)>0)
            print('cell',j,'interval',p,q,'positive Bernstein coefficients (floor)',[t//1 for t in coeff])
        for p,q,cap in ((A,min(B,F(1082,1000)),caps[0]),(max(A,F(2062,1000)),B,caps[2])):
            if p>=q: continue
            lo,hi,mid=(gap(t,cap,small) for t in (p,q,(p+q)/2))
            need(min(lo,hi,2*mid-(lo+hi)/2)>0)
            print('Bound for 0.23 holds in cell',j,'over',p,q)
    need(8*T*T<F(230781,10**6)**2)
    print('PASS exact comparisons for A < 230781/1000000 with pair expectation <=',T)
    print('Only (1.082, 2.062) remains to check for 0.23.')

if __name__=='__main__':run()
