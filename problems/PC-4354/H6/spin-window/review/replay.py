"""Second arithmetic pass. Run from the release root with python -I -B review/replay.py.
Uses the pinned algebra tables. Replaces the compressed accumulator with direct
Python integers. At formal zero it exercises the ordinary energy routine too.
Reads the saved table without writing to it.
"""
from pathlib import Path
import json, sys
from fractions import Fraction as F
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
import bootstrap
bootstrap.verify()
import anchor
ck=anchor.ck
np=anchor.np
original=ck.contract
stats=[0,0]
def direct(table,Y,n):
    I,J,K,V=table
    y=Y.tolist()
    out=[0]*n
    for i,j,k,v in zip(I.tolist(),J.tolist(),K.tolist(),V.tolist()):
        out[k]+=int(y[i][j])*v
    stats[0]+=1
    stats[1]+=len(V)
    return np.array(out,dtype=object)
ck.contract=direct
def check_row(z,blocks,stationary,q,full,t,mu,c):
    a,r=ck.start(z,q)
    for pos,(i,X) in enumerate(ck.ints(z,'eblocks',2).tolist()):
        e=blocks[i]
        R=ck.vectors(z,'E%d'%pos,e)
        r-=ck.eeb(e,R,F(X,4),t,mu,len(r))
    for pos,i in enumerate(ck.ints(z,'blocks%d'%c,1).tolist()):
        r-=ck.square(z,'R%d_%d'%(c,pos),blocks[i])
    # Apply every stationary coefficient, then accumulate without float conversion.
    for f,s in zip(ck.ints(z,'lam%d'%c,1).tolist(),stationary,strict=True):
        for k,v in s.items():
            r[k]-=f*v*2**58
    reduced={}
    for a,expansion in zip(r,full,strict=True):
        if not a: continue
        for k,v in expansion.items():
            reduced[k]=reduced.get(k,0)+int(a)*v
    unit=reduced.pop(ck.ids[(),()],0)
    return F(sum(map(abs,reduced.values()))-unit,2**92)
def run():
    ck.quadrature()
    rows=json.loads((HERE/'computed.json').read_bytes())
    count=0
    for group in ('a','b'):
        d=bootstrap.ROOT/'cert'/group
        ck.ids.clear()
        ck.mons.clear()
        ck.memo.clear()
        ck.canon(((),()))
        bl,st,q=ck.load_ops(d)
        full=ck.spin_reduction()
        print('Rebuilt',group,len(bl),'blocks,',len(full),'moments',flush=True)
        for p in sorted(d.glob('k_*.npz')):
            chosen=[r for r in rows if r[0]==p.name]
            with np.load(p,allow_pickle=False) as z:
                for j,row in enumerate(chosen):
                    mu=F(row[3])
                    for t,k,c in [(F(0),row[4],j),(F(1,4),row[5],j),(F(319,1000),row[6],j+len(chosen))]:
                        got=check_row(z,bl,st,q,full,t,mu,c)
                        if got!=F(k): raise ArithmeticError((row,t,got))
                        count+=1
                print('Verified',p.name,len(chosen)*3,'exact residual bounds',flush=True)
    if count!=45: raise ArithmeticError(count)
    norm=anchor.angular.bound(160)
    if norm!=F(json.loads((HERE/'confirmation.json').read_bytes())['angular']):
        raise ArithmeticError('Angular bound')
    print('PASS',count,'bounds,',*stats[:1],'direct contractions,',stats[1],'table terms, angular bound',norm)
if __name__=='__main__':
    run()
