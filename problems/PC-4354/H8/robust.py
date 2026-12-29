"""Uniform inequalities for arbitrary bounded reweighting of the specified archives."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
import harmonic as h
from locking import per_chain
from source import snapshots,table


def certificate(a,b,scale):
    """Certify sum(w*a)/sum(w*b)>m/scale. b is a positive-denominator upper bound.
    The b arrays here have the same scale as their a. Only positive m are tested.
    """
    def margin(m):
        residual=scale*a-m*b
        return int(sum(np.where(residual<0,31**2,19**2)*residual))
    lo,hi=0,scale
    h.require(margin(lo)>0 and margin(hi)<0,'bracket')
    while hi-lo>1:
        mid=(hi+lo)//2
        if margin(mid)>0:
            lo=mid
        else:
            hi=mid
    return lo,margin(lo)


def main(folder=None):
    results=[]
    for state,o in snapshots(folder):
        if 'nngpeps' not in state and 'nnfpeps' not in state:
            continue
        (u,bu),(d,bd),(v,bv),(w,bw)=h.mixed(o)
        dr,bdr=h.mixed(o.swapaxes(2,3))[1]
        h.require(bdr==bd and bv%bu==bv%bw==0,'scale')
        # w is C^2 here. The statistical weights are independent variables.
        _,wh=per_chain(w)
        ul,_=per_chain(u)
        _,vh=per_chain(v)
        numerator=12*(bv//bu)*ul-9*vh
        denominator=4*(bv//bw)*wh
        scale=10**9
        r,mr=certificate(numerator,denominator,scale)
        dl,_=per_chain(d-dr)
        base=np.full(len(dl),2*10**28*bd,dtype=object)
        t,mt=certificate(dl,base,scale)
        # Bound the charge power difference per site, using its (pi,pi) competitor.
        L=o.shape[-1]
        sign=(-1)**np.indices((L,L)).sum(0)
        M=(o.sum(axis=1,dtype=np.int64)*sign).sum((1,2))**2
        wl,_=per_chain(w)
        gap=wl-M.astype(object)*(2*10**28)
        check=int(sum(np.where(gap<0,31**2,19**2)*gap))
        row=dict(state=state,scale=scale,Rfixed_lower=r,margin_R=mr,
                 D_minus_rot_lower=t,margin_D=mt,charge_margin_vs_M=check)
        results.append(row)
        print(state,'R(3/2) >',r/scale,'D-Drot >',t/scale,'charge beats M:',check>0)
    h.require(len(results)==5,'states')
    table('robust.csv',results)


if __name__=='__main__':
    main(*sys.argv[1:])
