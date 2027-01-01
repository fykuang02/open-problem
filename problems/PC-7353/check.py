"""Finite reversible ring controls plus 3D averaging-window quadrature."""
from itertools import permutations, combinations
from collections import defaultdict
import numpy as np

def test(diam, bins, width):
    L, N = 11, len(diam)
    pairs = list(combinations(range(N),2))
    def gap(x,i,j):
        d=abs(x[i]-x[j])
        return min(d,L-d)-(diam[i]+diam[j])/2
    states=[x for x in permutations(range(L),N) if min(gap(x,i,j) for i,j in pairs)>=0]
    D={x:r for r,x in enumerate(states)}
    X=np.array(states)
    K=len(states)
    hits=np.array([[any(gap(x,j,i)<width/2 for i in range(N) if i!=j)
                    for j in range(N)] for x in states])
    def groups(r):
        g=defaultdict(list)
        for ix,x in enumerate(states):
            g[tuple(t if min(t,L-t)>r else -1 for t in x)].append(ix)
        return g
    W=np.zeros((K,K))
    for x,a in D.items():
        for i in range(N):
            for step in (-1,1):
                y=list(x)
                y[i]=(y[i]+step)%L
                if tuple(y) in D: W[a,D[tuple(y)]]=1+i/4
    def modes(M,F):
        ev,vec=np.linalg.eigh(np.diag(M.sum(axis=1))-M)
        return ev, (abs(vec.T@F)**2).sum(axis=1)
    l=2
    err=0
    for bin_ in bins:
        obs=(X[:,bin_]==0).sum(axis=1)
        err+=sum(len(ids)*(obs[ids].mean()-obs.mean())**2/K for ids in groups(l).values())**.5
    tests, nearfail=0,0
    for h in (1,3,5):
        k=2*np.pi*h/L
        F=np.exp(1j*k*X)
        ev,wgt=modes(W,F)
        for R in (3,4):
            scale=L/(K*N*(2*R+1))
            ee,ww=[],[]
            p=0
            for ext,ids in groups(R).items():
                I=[j for j,z in enumerate(ext) if z<0]
                if not I: continue
                local=F[ids][:,I]
                m=local.mean(axis=0)
                p+=scale*len(ids)*sum(abs(m)**2)
                for cls in bins:
                    J=[j for j in cls if j in I]
                    if not J: continue
                    z=F[ids][:,J].mean(axis=0)
                    assert sum(abs(z)**2)<=abs(sum(z))+4*hits[ids][:,J].sum()/len(ids)+1e-10
                    for i,j in combinations(J,2):
                        for a in ids:
                            y=list(states[a])
                            y[i],y[j]=y[j],y[i]
                            if tuple(y) not in D:
                                assert hits[a,i] or hits[a,j]
                                nearfail+=1
                e,w=modes(W[np.ix_(ids,ids)],local-m)
                ee.extend(e)
                ww.extend(w*scale)
            e,w=np.array(ee),np.array(ww)
            assert abs(p+w.sum()-1)<1e-11
            core=np.arange(l-R,R-l+1)
            f=len(core)/(2*R+1)
            bound=4*hits.mean()+1-f+f*(abs(np.exp(1j*k*core).mean())+err*L/N)
            assert p<=bound+1e-11
            for t in (.01,.2,2,30):
                fs=(wgt@np.exp(-t*ev))/(K*N)
                res=(wgt@(1/(1+t*ev)))/(K*N)
                cav=p+w@(1/(1+t*e))
                assert fs<=res+1e-10 and res<=cav+1e-10
                for s in (.1,.6,1.7):
                    b=p+w[e<s].sum()
                    assert cav<=b+(1-b)/(1+t*s)+1e-10
                    tests+=1
    print("diameters",diam,"states",K,"resolvent checks",tests,
          "invalid swaps counted over probes",nearfail)
    return nearfail

assert test([2,2,2],[[0,1,2]],0)==0
assert test([1.75,2,2.25],[[0,1,2]],0.5)>0
assert test([1.75,2,2.25],[[0],[1],[2]],0)==0
x,w=np.polynomial.legendre.leggauss(80)
for z in (.4,1,3,7,18):
    val=3*(np.sin(z)-z*np.cos(z))/z**3
    assert abs(val-.75*w@((1-x*x)*np.cos(z*x)))<1e-12
print("3D ball Fourier transform verified at five arguments")
