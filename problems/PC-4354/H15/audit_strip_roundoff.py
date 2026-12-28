"""Stress the H15 strip truncation on independent rational trials.

Run with 'python -IBO audit_strip_roundoff.py'. No strip input
or numerical factorization. The sampled exact amplitudes have denominator
2**160 so rounding of the 45-bit transfer environments really takes place.
"""
from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
from random import Random
import io, sys

folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
sys.path.insert(0,str(folder))
import verify_strip as st
import numpy as np

Q=1<<20
D=1<<45
C=1<<12
g=F(10001,10000)
def need(ok):
    if not ok: raise ArithmeticError('strip roundoff audit failed')

def limits():
    need((st.Q,st.D,st.C,st.L,st.Y)==(Q,D,C,128,4))
    need((F(193,96)-1)**2 > g)
    need(192*(2**28*Q+Q)+1 < 2**63)
    need(192*Q**2 + Q//2 < 2**63)
    need(180*8*D+C < 2**63)
    need(2048*192*Q**2 < 2**63)
    need(4*512*512*Q**2 < 2**63)
    for w in [136,176]:
        # Closed form from A=g I+(w/C)*g*lower_shift, lower_shift**2=0
        eps=F(193,D)
        u=4*eps*sum(g**i for i in range(128))
        v=sum((4*eps+F(96,D)+F(w,C)*eps+4*eps*i*F(w,C))*g**i for i in range(128))
        need(u < F(3,10**9) and v < F(11,10**9))
        print(w,'u,v upper in units of 1e-12',(-(-u*10**12//1),-(-v*10**12//1)))
        yield u,v

def hopping(wrap):
    out={}
    for a in range(128):
        x,y=divmod(a,4)
        for dx,dy,h in [(0,1,-5),(1,0,-5),(1,1,1),(1,-1,1)]:
            if x+dx>=32 or not wrap and (y+dy not in range(4)): continue
            b=4*(x+dx)+(y+dy)%4
            pair=max(a,b),min(a,b)
            need(pair not in out)
            out[pair]=h
    need(len(out)==(500 if wrap else 406))
    need(max(i-j for i,j in out)==(7 if wrap else 5))
    need(max(40+8*sum(abs(z) for (j,k),z in out.items() if j==i) for i in range(128))==(176 if wrap else 136))
    for i in range(128):
        for j in range(i):
            need(out.get((i,j),0)==st.coefficient(i,j,wrap))
    return out

def trial(active,seed):
    rng=Random(seed)
    frozen=sorted(set(range(128))-set(active))
    f=[set(rng.sample(frozen,53)), set(rng.sample(frozen,54))]
    omask=sum(1<<(2*i+s) for s in (0,1) for i in f[s])
    sites=[]
    width={(0,0):1}
    transitions={}
    t=0
    for i in range(128):
        ans=[{} for _ in range(4)]
        if i in active:
            ts=range(4)
            t+=1
        else:
            ts=[(omask>>(2*i))&3]
        prev={}
        uf,vf=[sum(x<=i for x in w) for w in f]
        for (a,b),m in width.items():
            for z in ts:
                dst=(a+(z&1),b+(z>>1))
                if not(0<=3-(dst[0]-uf)<=8-t and 0<=2-(dst[1]-vf)<=8-t):continue
                prev.setdefault(dst,[]).append((z,m,(a,b)))
        nxt={}
        for dst,items in prev.items():
            r=sum(m for z,m,k in items)
            if i in active:
                n=min(3,r,comb(8-t,3-dst[0]+uf)*comb(8-t,2-dst[1]+vf))
                v=[rng.randint(1,499) for j in range(r)]
                vv=sum(y*y for y in v)
                B=[[Q*(j==k)-(2*v[j]*v[k]*Q+vv//2)//vv for k in range(n)] for j in range(r)]
            else:
                n=r
                B=[[Q*(j==k) for k in range(n)] for j in range(n)]
            nxt[dst]=n
            # exact upper Gram row sums
            for k in range(n):
                need(sum(abs(sum(B[j][k]*B[j][l] for j in range(r))) for l in range(n))<=g*Q**2)
            start=0
            for z,m,k in items:
                mat=B[start:start+m]
                ans[z][dst]=np.array(mat,dtype=np.int64)
                if i in active:transitions[i,k,z]=mat
                start+=m
        width=nxt
        sites.append(ans)
    need(width=={(56,56):1})
    weights={}
    for us in combinations(sorted(active),3):
        for ds in combinations(sorted(active),2):
            mask=omask+sum(1<<(2*i) for i in us)+sum(2<<(2*i) for i in ds)
            vec=[1]
            for i in sorted(active):
                src=tuple(sum(j<i for j in w) for w in (tuple(f[0])+us,tuple(f[1])+ds))
                mat=transitions[i,src,(mask>>(2*i))&3]
                vec=[sum(x*y for x,y in zip(vec,row)) for row in zip(*mat)]
            need(len(vec)==1)
            weights[mask]=vec[0]
    need(len(weights)==1568)
    return sites,weights

def exact(weights,edges):
    norm=energy=0
    for mask,x in weights.items():
        norm+=x*x
        energy+=40*x*x*sum((mask>>(2*j))&3==3 for j in range(128))
        for (i,j),h in edges.items():
            for s in (0,1):
                a,b=2*j+s,2*i+s
                if (mask>>a)&1 and not ((mask>>b)&1):
                    y=weights.get(mask^(1<<a)^(1<<b),0)
                    sign=(-1)**((mask>>(a+1))&((1<<(b-a-1))-1)).bit_count()
                    energy+=2*h*x*y*sign
    return F(norm,Q**16),F(energy,C*Q**16)

def main():
    err=list(limits())
    edges=[hopping(w) for w in (False,True)]
    maxn=maxh=F()
    for j,active in enumerate([list(range(8)),list(range(120,128)),[0,3,4,7,120,123,124,127],[3,4,5,6,12,15,16,19]]):
        sites,weights=trial(active,3341+j)
        for w in (False,True):
            with redirect_stdout(io.StringIO()):n,h=st.contract(sites,w)
            N,H=exact(weights,edges[w])
            dn,dh=abs(F(n,D)-N),abs(F(h,D)-H)
            u,v=err[w]
            need(0<dn<=u and 0<dh<=v)
            need(N>u and F(n,D)>u)
            if F(h,D)+v<0:
                need(H/N<=(F(h,D)+v)/(F(n,D)+u))
            maxn=max(maxn,dn)
            maxh=max(maxh,dh)
            print('case',j,'wrap',w,'error in units 1/D rounded up',-(-dn*D//1),-(-dh*D//1))
    print('PASS 8 nonexact rounded contractions against full-precision Fock values')

if __name__=='__main__':main()
