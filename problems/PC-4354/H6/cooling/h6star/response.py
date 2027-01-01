"""Construct exact short-operator maps and certify a common field displacement."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'h6'))
from extend import *
from star import entries,lifts,matrices
from star_verify import G
def shortmaps():
    # Reuse the pure spin, character and charge checks of the complete calculation.
    cf.ids.clear();cf.mons.clear();cf.memo.clear()
    cf.canon(((),()))
    raw=json.loads((root/'upstream'/'cert'/'c'/'ops.json').read_bytes())['blocks']
    assert len(raw)==50
    bl=[None]*40
    for i in range(40,50):
        b=raw[i];g,chi=zip(*b['H'])
        assert b['kind']=='eeb'
        ops=[cf.poly(p) for p in b['ops']]
        charges={sum(1 if x%2==0 else 0 for x in Q)-sum(1 if x%2==0 else 0 for x in P) for op in ops for P,Q in op}
        assert charges=={1 if i<45 else -1}
        left=[cf.adj(p) for p in ops]
        rg=[[cf.act(a,p) for a in g] for p in ops]
        e=dict(kind='eeb',ch=charges.pop(),n=len(ops),two=True)
        e['G']=cf.pairs(left,rg,chi)
        e['R']=cf.pairs(left,rg,chi,True)
        e['F']={k:cf.flip_entries(e[k]) for k in ('G','R')}
        for s in (0,1):
            for k in ('G','R'):
                assert sum(map(abs,cf.part(e,k,s)[-1].tolist()))<2**31
        bl.append(e)
    return bl
def inputs(bl,cell):
    z=np.load(root/'upstream'/'cert'/'c'/('f_s'+str(cell)+'.npz'),allow_pickle=False)
    B=cf.ints(z,'eblocks',2).tolist()
    E=[cf.vectors(z,'E%d'%q,bl[b]) for q,(b,_,_) in enumerate(B)]
    return factors(z,bl,B,E,t)
if __name__=='__main__':
    if not __debug__:raise ArithmeticError
    cf.quadrature()
    bl=shortmaps()
    print('shortmaps',len(cf.mons),flush=True)
    for cell in (4,5,3):
        fg=inputs(bl,cell)
        for r in ({4:[0,4,6,8,10,12],5:[0,-1],3:[0,1,2]}[cell]):
            b,e=slope(bl,fg,r)
            print('cell',cell,'r',r,'upper',float(b),'error',float(e),flush=True)
