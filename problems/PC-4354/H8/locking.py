"""Configuration-level harmonic tests. The certificate applies only to unweighted files."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
import json
import numpy as np
import harmonic as h
from source import snapshots, table, OUT
from bounded.archive16 import load_runs, weights


def per_chain(a):
    # Common denominator for the real-part bounds. All large products use Python ints.
    q=2*10**28
    ends=np.array([[int(l*q),int(u*q)] for l,u in h.bounds()],dtype=object)
    h.require(all((l*q).denominator==(u*q).denominator==1 for l,u in h.bounds()),'scale')
    return ends.T@np.maximum(a,0)+ends[:,::-1].T@np.minimum(a,0)


def certify(records):
    (u,bu),(_,bd),(v,bv),(w,bw)=records
    h.require(bu*bu==bv*bw,'power scaling')
    lo,hi=per_chain(u)
    _,vhi=per_chain(v)
    _,whi=per_chain(w)
    pos=lo>0
    # Strict |phase| < pi/4. A lower count, so ties and ambiguous records can be omitted.
    good=pos & (2*lo*lo > vhi*whi)
    h.require(np.all((vhi>=0)&(whi>=0)), 'negative intensity')
    n=u.shape[1]
    data={}
    iv=[]
    for k,(a,d) in zip(('B','D','Z4','C2'),records):
        num=a.sum(axis=1)
        data[k]=dict(coeff=list(map(int,num)),den=n*d)
        iv.append(h.enclose(num,n*d))
    (b0,b1),di,(v0,v1),(w0,w1)=iv
    h.require(v0>0 and w0>0,'zero denominator')
    low=F() if b0<=0<=b1 else min(b0*b0,b1*b1)
    ri=(low/(v1*w1),max(b0*b0,b1*b1)/(v0*w0))
    fixed=((12*b0-9*v1)/4,(12*b1-9*v0)/4)
    fi=(min(fixed[0]/w0,fixed[0]/w1),max(fixed[1]/w0,fixed[1]/w1))
    qi=10**15
    def bracket(y):
        return [int(y[0]*qi//1),int(-(-y[1]*qi//1))]
    data.update(n=n,positive_lower=int(pos.sum()),negative_lower=int((hi<0).sum()),
                aligned45_lower=int(good.sum()),scale=qi,D_interval=bracket(di),
                R_interval=bracket(ri),fixed_interval=bracket(fi))
    for k,mask in [('positive',pos),('aligned45',good)]:
        num=w[:,mask].sum(1)
        data[k+'_power_coeff']=list(map(int,num))
        data[k+'_power_lower']=int(h.enclose(num,n*bw)[0]*qi//w1)
    return data,pos,good


def columns(occ,exact):
    rec=h.mixed(occ)
    b,d,z4,c2=[h.real(a,s) for a,s in rec]
    z,cc,b2=h.direct(occ)
    np.testing.assert_allclose([b,z4,c2],[b2,abs(z)**4,abs(cc)**2],atol=1e-15,rtol=1e-12)
    if exact:
        doc,positive,good=certify(rec)
    else:
        doc=None
        positive=b>1e-17
        good=positive & (2*b*b>c2*z4+1e-22)
    x=np.column_stack((np.ones(len(b)),b,d,z4,c2,(z*z).real,(z*z).imag,
                       cc.real,cc.imag,positive,positive*c2,good,good*c2))
    return x,doc


def measure(x):
    _,b,d,z4,c2,r,i,s,t,p,pw,g,gw=(x/x[...,:1]).T
    return np.stack((b,d,z4,c2,b/z4,b*b/z4/c2,(3*b-2.25*z4)/c2,
                     r*s-i*t,p,pw/c2,g,gw/c2),axis=-1)


labels='B D Z4 C2 alpha R R_fixed B_independent pos pos_power align45 align45_power'.split()


def stats(key,axis,x,blocks):
    # For A+B x contains the two weighted records summed within each paired ID.
    total=x.sum(0)
    y=measure(total)
    errors=[]
    for m in blocks:
        group=x.reshape(-1,m,x.shape[1]).sum(1)
        jk=measure(total-group)
        errors.append(jk.std(0)*np.sqrt(len(jk)-1))
    d=dict(state=key,axis=axis,chains=len(x),blocks='/'.join(map(str,blocks)))
    for k,v,e in zip(labels,y,np.max(errors,axis=0)):
        d[k]=v
        d[k+'_jk']=e
    print(key,axis,'D*1e6 %.3f (%.3f) R %.7f (%.7f) aligned %.6f'%(
        1e6*d['D'],1e6*d['D_jk'],d['R'],d['R_jk'],d['align45']))
    return d


def main(chen=None,runs=None):
    cert={}
    rows=[]
    for key,o in snapshots(chen):
        for axis,a in [('x',o),('y',o.swapaxes(2,3))]:
            x,doc=columns(a,True)
            r=stats(key,axis,x,[1,16,64,128])
            rows.append(r)
            for k in ('D','R'):
                l,u=doc[k+'_interval']
                h.require(l/doc['scale']-1e-12<=r[k]<=u/doc['scale']+1e-12,'interval')
            cert[key+'_'+axis]=doc
    archived=load_runs(runs)
    for axis in 'xy':
        chunks={}
        for k,(ix,o,e) in archived.items():
            x,_=columns(o if axis=='x' else o.swapaxes(2,3),False)
            chunks[k]=x*weights(e)[:,None]
        np.testing.assert_array_equal(archived['passA'][0],archived['passB'][0])
        chunks['paired']=chunks['passA']+chunks['passB']
        for k,x in chunks.items():
            rows.append(stats('bounded_'+k,axis,x,[1,6]))
    table('mix.csv',rows)
    (OUT/'exact.json').write_text(json.dumps(cert,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    main(*sys.argv[1:])
