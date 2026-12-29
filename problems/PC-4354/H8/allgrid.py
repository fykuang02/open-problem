"""Integer interval DFT. Uniform worst-case peak gaps on every stored configuration set."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from math import isqrt
import numpy as np
from source import snapshots,table
from harmonic import require,bounds,sqrt_floor


S=8192


def half_angle(j):
    """Enclose cos(j*pi/16) via half-angle reduction and round it to nearest/S."""
    j=min(j%32,(-j)%32)
    if j==8:
        return 0
    if j>8:
        return -half_angle(16-j)
    lo,hi=bounds()[j]
    q=10**28
    a=sqrt_floor((1+lo)/2,q)
    b=sqrt_floor((1+hi)/2,q)+F(1,q)
    k=int(S*a+F(1,2))
    require(k==int(S*b+F(1,2)), 'rounding')
    return k


def interval(o,L):
    """Lower and upper power numerators, scaled by S^2. No volume normalization."""
    indices=np.arange(L)
    phase=np.array([half_angle(i) for i in range(32)],np.int64)
    p=(np.outer(indices,indices)*(32//L))%32
    c,s=phase[p],phase[(8-p)%32]
    a,b=o@c,o@s
    r=(c@a-s@b+S//2)//S
    t=(c@b+s@a+S//2)//S
    e=2*L**2+2
    def square(sign):
        return np.maximum(0,abs(r)+sign*e)**2+np.maximum(0,abs(t)+sign*e)**2
    return square(-1),square(1)


def check(state,o,charge):
    L=o.shape[-1]
    V=L**2
    q,fac=((L//8,0),1) if charge else ((7*L//16,L//2),4)
    # Each block sum fits a signed machine word. Totals require Python integers.
    block_size=32
    require(2*(S*V+2*(2*V+2))**2*961*block_size<2**63,'block range')
    require(len(o)%block_size==0,'block shape')
    sums=np.zeros((L,L),dtype=object)
    unweighted=np.zeros_like(sums)
    min_peak=max_peak=0
    for block in np.array_split(o,len(o)//block_size):
        up,dn=block.astype(np.int64).transpose(1,0,2,3)
        f=up+dn if charge else up-dn
        require(np.max(abs(f).sum((1,2)))<=V,'l1')
        low,high=interval(f,L)
        # Exact zero mode of n-rho or of twice Sz, all other modes unchanged.
        high[:,0,0]=low[:,0,0]=0
        ref=low[:,q[0],q[1]]
        min_peak+=int(ref.sum())
        max_peak+=int(high[:,q[0],q[1]].sum())
        gap=ref[:,None,None]-high
        sums+=np.minimum(361*gap,961*gap).sum(0)
        unweighted+=gap.sum(0)
    keep=np.ones_like(sums,bool)
    keep[q]=keep[-q[0],-q[1]]=False
    masks={'all':keep}
    if charge:
        i,j=np.indices((L,L))
        masks['axes']=keep&((i==0)|(j==0))
        masks['central']=keep&(np.minimum(i,L-i)<=L//4)&(np.minimum(j,L-j)<=L//4)
    for domain,m in masks.items():
        ix=np.unravel_index(np.where(m,sums,int(sums.max())+1).argmin(),sums.shape)
        margin=int(sums[ix])
        pure=int(unweighted[m].min())
        den=fac*S*S*V*len(o)
        # Only positive margins certify dominance. Report the *unnormalized* signed
        # test margin in all cases and a normalized lower bound on success only.
        yield dict(state=state,channel='N' if charge else 'Sz',domain=domain,
                   target='%d %d'%q,limiting='%d %d'%ix,tested=int(m.sum()),
                   mean_lower_num=min_peak,mean_upper_num=max_peak,mean_den=den,
                   unweighted_margin=pure,weighted_margin=margin,
                   gap_den=961*den,lower=margin/(961*den) if margin>0 else '')


def main(folder=None):
    rows=[]
    for state,o in snapshots(folder):
        if 'nngpeps' not in state and 'nnfpeps' not in state:
            continue
        for charge in [True,False]:
            for r in check(state,o,charge):
                print(state,r['channel'],r['domain'],r['limiting'],r['lower'])
                if r['channel']=='Sz' or o.shape[-1]==32:
                    require(r['weighted_margin']>0,'peak gap')
                rows.append(r)
    require(len(rows)==20,'rows')
    table('allgrid.csv',rows)


if __name__=='__main__':
    main(*sys.argv[1:])
