"""Build and locally cache exact operator tables from the pinned field checker."""
import os,sys
from pathlib import Path
root=Path(__file__).resolve().parent
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[key]='1'
sys.path.insert(0,str(root/'upstream'))
import check_field as cf
import numpy as np
import json,gzip
from fetch import repo,commit
def prepare(d):
    cf.ids.clear();cf.mons.clear();cf.memo.clear();cf.canon(((),()))
    BL,ST,Q=cf.load_ops(root/'upstream'/'cert'/d)
    cf.memo.clear()
    full=cf.spin_reduction()
    print(d,'N',len(cf.mons),'independent',sum(len(m)==1 and i in m for i,m in enumerate(full)),flush=True)
    cf.memo.clear()
    data={}
    def shrink(e):
        I,J,K,V=e
        assert int(abs(V).sum())<2**31
        if len(V):
            assert max(I.max(),J.max())<=400 and K.max()<1000000 and abs(V).max()<32767
        return [I.astype('i2'),J.astype('i2'),K.astype('i4'),V.astype('i2')]
    for b,e in enumerate(BL):
        for k in ('G','C','R'):
            if k in e:
                for s in range(1+int(e['two'])):
                    for i,a in enumerate(shrink(cf.part(e,k,s))): data[f'{b}_{k}_{s}_{i}']=a
    info={k:[{u:m[u] for u in m if u in ('kind','n','q','two','ch')} for m in BL] for k in ['BL']}
    info.update(ST=ST,Q=Q,mons=cf.mons,full=[[(i,v.numerator,v.denominator) for i,v in row.items()] for row in full])
    with gzip.open(root/f'{d}.json.gz','wt',encoding='ascii',compresslevel=2) as f: json.dump(info,f)
    np.savez_compressed(root/f'{d}.npz',**data)
    print(d,'done',flush=True)
def load(d):
    cf.ids.clear();cf.mons.clear();cf.memo.clear()
    with gzip.open(root/f'{d}.json.gz','rt',encoding='ascii') as f: info=json.load(f)
    cf.mons.extend((tuple(P),tuple(Q)) for P,Q in info['mons'])
    cf.ids.update({m:i for i,m in enumerate(cf.mons)})
    BL=info['BL']
    with np.load(root/f'{d}.npz',allow_pickle=False) as data:
        for b,e in enumerate(BL):
            for k in ('G','C','R'):
                for s in range(1+int(e['two'])):
                    if f'{b}_{k}_{s}_0' not in data: continue
                    x=e if s==0 else e.setdefault('F',{})
                    x[k]=[data[f'{b}_{k}_{s}_{i}'] for i in range(4)]
    to_int=lambda seq:[{int(k):v for k,v in row.items()} for row in seq]
    return BL,to_int(info['ST']),to_int(info['Q']),[{i:cf.F(a,b) for i,a,b in row} for row in info['full']]
if __name__=='__main__':
    cf.quadrature()
    for d in ('c','d'): prepare(d)
