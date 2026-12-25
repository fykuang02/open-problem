"""New low-temperature endpoint tests for the fixed v5 H6 certificate data.
Works with the original two checker modules and their original data.
No serialization of Python objects. The T=0 row is a formal affine endpoint.
"""
from pathlib import Path
import sys, hashlib, json, time, os
from fractions import Fraction as F
HOME=Path(__file__).resolve().parent
ROOT=HOME/'public'
def need(val,msg):
    if not val: raise ArithmeticError(msg)
for fn,sha in [('check_dressed.py','c95491b5a13487aa162a3a76ac2d665f74c4408b3440979dfcd9dcaaa9de5fa6'),
               ('angular.py','0cb99f4807689ac529e55a19daf16e032fe1d2e61419025a1062c65818756886')]:
    need(hashlib.sha256((ROOT/fn).read_bytes()).hexdigest()==sha,fn+' mismatch')
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.insert(0,str(ROOT))
import check_dressed as ck
import numpy as np
import angular
lo=F(1,4)
hi=F(319,1000)
PI=F(314159266,10**8)

def anchor(fn,bl,st,q,full,mu,j):
    # All multipliers other than the energy-entropy factors are copied from
    # the matching low-temperature corner. At formal T=0, E only has two terms.
    n=len(ck.mons)
    with np.load(fn,allow_pickle=False) as z:
        amp,r=ck.start(z,q)
        for h,(b,x) in enumerate(ck.ints(z,'eblocks',2).tolist()):
            e=bl[b]
            R=ck.vectors(z,'E%d'%h,e)
            c=mu*e['ch']*ck.QC
            need(c.denominator==1,'chemical scaling')
            Y=ck.gram(R[:,0])
            r-=ck.contract(e['C'],Y*ck.QC,n)+ck.contract(e['G'],Y*int(c),n)
        for h,b in enumerate(ck.ints(z,'blocks%d'%j,1).tolist()):
            r-=ck.square(z,'R%d_%d'%(j,h),bl[b])
        return ck.finish(r,ck.ints(z,'lam%d'%j,1),st,full)[0]

def group(g):
    d=ROOT/'cert'/g
    ck.ids.clear();ck.mons.clear();ck.memo.clear()
    ck.canon(((),()))
    bl,st,q=ck.load_ops(d)
    full=ck.spin_reduction()
    print(g,len(bl),len(ck.mons),'built',flush=True)
    for fn in sorted(d.glob('k_*.npz')):
        cell,a,ks,_=ck.cell(fn,bl,st,q,full)
        t,u,l,h=cell
        need((t,u,a)==(lo,hi,-160),'Mismatched cell')
        ends=[h] if l<=-99 else [l,h]
        need([T for T,k in ks]==[lo]*len(ends)+[hi]*len(ends),'bad ordering')
        for j,m in enumerate(ends):
            k0=anchor(fn,bl,st,q,full,m,j)
            kl=ks[j][1]
            kh=ks[j+len(ends)][1]
            need(min(k0,kl,kh)>0 and kl*PI<16*lo and kh*PI<16*hi,'original certificate')
            cut=k0/(16/PI+(k0-kl)/lo)
            print(fn.name,str(m),'k0,kl,kh',*[str(x) for x in (k0,kl,kh)],'cut',round(float(cut),9),flush=True)
            yield [fn.name,str(l),str(h),str(m),str(k0),str(kl),str(kh)]
        yield None

def run():
    ck.quadrature()
    rows=[]
    for g in ('a','b'):
        for r in group(g):
            if r:
                rows.append(r)
                (HOME/'computed.json').write_bytes((json.dumps(rows,indent=2)+'\n').encode('ascii'))
    bound=angular.bound(160)
    print('angular',str(bound),flush=True)
    need(bound<F(64,10),'angular')
    need(len(rows)==15,'corner count')
    stamp={'angular':str(bound),'sha256':hashlib.sha256((HOME/'computed.json').read_bytes()).hexdigest()}
    (HOME/'confirmation.json').write_text(json.dumps(stamp,indent=2)+'\n',encoding='ascii')
    print('All finite base and extra rows computed.',flush=True)
if __name__=='__main__':run()
