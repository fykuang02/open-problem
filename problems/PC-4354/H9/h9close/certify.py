"""Enclose the exact Metropolis comparison at each disputed binary64 state."""
from pathlib import Path
import sys,json,os,csv
from fractions import Fraction as Q
from collections import Counter
from hashlib import sha256
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'vmcaudit'))
from support import require,DATA,read,SHA,scaled
for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS']:os.environ[n]='1'
sys.path.insert(0,str(root.parent/'h9vmc'))
import numpy as np
from pure import initial,state,HOME
def dyadic(a,D):
    return np.array([scaled(float(x),D) for x in a.flat],dtype=object).reshape(a.shape)
def norm(a):
    return max(map(int,abs(a).sum(axis=1)))
def ratio(F,pos,s,a,j):
    # Convert a column replacement to a row replacement by transposition.
    x=F if s==0 else F.T
    old=x[np.ix_(pos[s],pos[1-s])]
    row=x[j,pos[1-s]]
    D=2**88
    A=dyadic(old,D)
    b=dyadic(row,D)
    B=dyadic(np.linalg.inv(old),2**112)
    T=D*2**112
    require(A.shape==B.shape==(112,112) and b.shape==(112,),'dimension')
    E=norm(np.eye(112,dtype=object)*T-A@B)
    require(E<T,'preconditioner')
    # y ~= b A^-1. All refinement operations are on Python integers.
    y=b@B;den=T
    for step in range(10):
        rem=b*den-y@A
        rad=Q(int(abs(rem).sum())*norm(B),den*(T-E))
        mid=Q(int(y[a]),den)
        if rad<Q(1,10**16):return max(Q(),abs(mid)-rad),abs(mid)+rad,Q(E,T)
        y=y*T+rem@B
        den*=T
    raise ArithmeticError('unresolved interval')
def jchange(m,pos,s,a,i,j):
    occ=np.zeros(256,dtype=int)
    for t in (0,1):
        require(len(set(pos[t]))==112 and min(pos[t])>=0 and max(pos[t])<256,'support')
        occ[pos[t]]+=t+1
    require(pos[s,a]==i and j not in pos[s] and 0<=j<256,'move')
    new=occ.copy()
    new[i]-=1+s;new[j]+=1+s
    # Full on-site and ordered pair sum. Include both directions with a half.
    q=lambda x:Q.from_float(float(x))
    tot=sum(q(m.h[k,new[k]])-q(m.h[k,occ[k]]) for k in (i,j))
    def term(k,l):
        return q(m.W[k,l,new[k],new[l]])-q(m.W[k,l,occ[k],occ[l]])
    tot+=sum(term(k,l)+(term(l,k) if l not in (i,j) else 0) for k in (i,j) for l in range(256))/2
    return tot
def exponential(x):
    if x<0:
        lo,hi=exponential(-x)
        return 1/hi,1/lo
    require(0<=x<=16,'exponential range')
    z=t=Q(1)
    for k in range(1,81):
        t*=x/k
        z+=t
    return z,z+t*x/81/(1-x/82)
def down(v):return (v.numerator*10**12)//v.denominator
def main():
    raw=(root/'events.json').read_text(encoding='ascii').encode('ascii')
    require(sha256(raw).hexdigest()=='7005d3aee11dcdb87a304817ad6fe80f00040d91cbcff4976372ba7e9eb76f95','event digest')
    events=json.loads(raw)
    require(len(events)==38 and len({(e['rep'],e['tag'],e['index'],e['sweep'],e['z']) for e in events})==38,'event IDs')
    # Read only external model inputs. The first basis matrix is identically zero.
    text=read(DATA/'models'/'model_16x16_L1_Stripe.txt',SHA['L1_Stripe'][0])
    require(text[10:12]==['1','0'] and all(float(x)==0 for x in text[12:12+65536]),'input')
    base=initial('Stripe')
    require(np.array_equal(base.F,np.array(text[12+65536:12+131072],float).reshape(256,256)),'basis')
    findings=[];matched=Counter()
    print('events SHA-256 after LF normalization',sha256(raw).hexdigest())
    h=sha256()
    for r,tag in sorted(set((e['rep'],e['tag']) for e in events)):
        man=json.loads((HOME/f'pure{r}'/'manifest.json').read_bytes())
        m=state(base,np.array(man['states'][tag]))
        for a in (m.F,m.h,m.W):h.update(a.astype('<f8').tobytes())
    require(h.hexdigest()=='039a06b89eeed95a4a523580f58a7fb9df15c86283961da7474eaf75f89781c7','binary tables')
    print('F,h,W SHA-256',h.hexdigest())
    for e in events:
        r,tag=e['rep'],e['tag']
        require(tag.endswith('_Stripe') and e['sweep']==1 and 0<=e['z']<240,'scope')
        man=json.loads((HOME/f'pure{r}'/'manifest.json').read_bytes())
        m=state(base,np.array(man['states'][tag]))
        s,a,i,j=[e[k] for k in ('spin','a','i','j')]
        require(s in (0,1) and 0<=a<112,'single replacement')
        p=np.array(e['before'],np.int64)
        require(p.shape==(2,112),'slots')
        lo,hi,defect=ratio(m.F,p,s,a,j)
        dx=jchange(m,p,s,a,i,j)
        f,g=exponential(2*dx)
        u=Q.from_float(e['u'])
        require(0<u<1,'uniform')
        # Compare the transition probability before truncation at one with u.
        lower=down(lo*lo*f-u);upper=-down(u-hi*hi*g)
        require(lower>0 or upper<0,'decision unresolved')
        take=lower>0
        require(take==(e['fresh']>0) and take!=(e['incremental']>0),'direction')
        matched['accept' if take else 'reject']+=1
        findings.append(dict(rep=r,tag=tag,index=e['index'],proposal=e['z'],spin=s,i=i,j=j,
                lower_1e12=lower,upper_1e12=upper,decision=int(take),defect_ceiling_1e12=-down(-defect)))
    with (root/'certified.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(findings[0]));w.writeheader();w.writerows(findings)
    print('verified disputes',len(findings),'accept',matched['accept'],'reject',matched['reject'])
    print('minimum distance in trillionths',min(max(row['lower_1e12'],-row['upper_1e12']) for row in findings))
    print('max scaled residual ceiling in trillionths',max(r['defect_ceiling_1e12'] for r in findings))
if __name__=='__main__':main()
