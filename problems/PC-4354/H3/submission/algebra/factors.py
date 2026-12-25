"""Read-only decoder for official Lean H3 file, pinned commit a1992a2.
Usage: python -I -B -S factors.py [path to H03 Solution.lean].
load(path) returns a dictionary with keys 'wd', 'rows', 'U', 'shape', 'Lm'.
wd[i] is the encoded list. rows[i] gives tuples (dx,dy,spin,fac).
fac 0,1,2,3 means hole, annihilation, number, creation. A single tuple of
factors is read in the same order as the operators from left to right.
U[j,k] is Ulo, Uhi or Ug for k in 'lo','hi','g', in interval j=0,1,2.
Its entries are the signed integers after removing the bias H, one row per
operator. shape[j,k]=(a1,a2,b1,b2,e) controls the D4 twisting of the columns.
Lm[j] contains the signed five terminal coefficients for both digits.
No SDP search, no floating-point operations.
"""
from pathlib import Path
import re,sys,hashlib
from functools import lru_cache

def need(b,msg='unexpected Lean data'):
    if not b: raise ValueError(msg)

def dig(w,v,i):
    return (v>>(w*i))% (1<<w)

def decode_wd(u):
    z=[]
    while u:
        c=u%8192
        z.append((c//256-16,c//8%32-16,c//4%2,c%4))
        u//=8192
    return tuple(z)

def transform(x,shape,h):
    a1,a2,b1,b2,e=shape
    data=list(x)
    n=0
    for r,negative in zip((a1,a2,b1,b2,e,e),
           (0,h//4&1,h&1,(h^h//4)&1,(156>>h)&1,(198>>h)&1)):
        source=n + (e if n==a1+a2+b1+b2 else -e) if (h&1 and n>=a1+a2+b1+b2) else n
        if r:
            data[n:n+r]=[-v if negative else v for v in x[source:source+r]]
        n+=r
    return data

def load(path):
    raw=Path(path).read_bytes()
    need(hashlib.sha256(raw).hexdigest()=='1edd45384a08b644ace04a24ccd00ae6be0d0f4752c2f99a5eedcd0d5cf62aa6','Incorrect H03 source')
    s=raw.decode()
    vals={k:int(v,16) for k,v in re.findall(r'^def (\w+) : ℕ := 0x([\da-f]+)$',s,re.M)}
    src={k:v for k,v in re.findall(r'^def (\w+)( .*?)$',s,re.M)}
    wd=[dig(72,vals['wd_'+str(i//128)],i%128) for i in range(1220)]
    rows=[decode_wd(x) for x in wd]
    U={}
    shapes={}
    lm={}
    result=dict(wd=wd,rows=rows,U=U,shape=shapes,Lm=lm,skew={},params={})
    for j in range(3):
        line=next(x for x in s.splitlines() if 'iv_boundV shd (Zm := Zm_'+str(j)+')' in x)
        params={x:int(y,0) for x,y in re.findall(r'\((\w+) := (0x[0-9a-f]+|\d+)\)',line)}
        result['params'][j]=params
        qa,sa=map(int,src['Cb_'+str(j)].split()[-6:-4])
        packed=vals['La_'+str(j)]
        # Triangular tables of skew multipliers, including diagonal h,h^-1 pairs.
        result['skew'][j]=[(dig(qa,packed,i)-(1<<(qa-1)))<<sa for i in range(60*61*4)]
        sub=s.split(line)[1].splitlines()[1]
        ranks=[int(x) for x in re.findall(r':= (\d+)\)',sub)]
        m=vals['Lq_'+str(j)+'_108']
        h,w,q,r,lg=(int(v,0) for v in src['Lm_'+str(j)].split()[-6:-1])
        need(h==params['H'] and lg==6)
        lm[j]=[[ (dig(q,m,2*k+i)-2**(q-1))<<r for k in range(5)] for i in range(2)]
        for idx,side in enumerate(('lo','hi','g')):
            gr=side=='g'
            nm='U'+side+'_'+str(j)
            definition=src[nm]
            match=re.search(r'\(prX (Z\w+) (Z\w+) (\w+) ([^)]*)\) (\w+)',definition)
            fZ,cZ,pq,numbers,mq=match.groups()
            B,H,R,w,lg,cl,p,cp,shift,r,o,cr,co,g=map(lambda x:int(x,0),numbers.split())
            shape=tuple(ranks[5*idx:5*idx+5])
            shapes[j,side]=shape
            need(H==params['H'] and B==1<<w and 2*H==B and sum(shape)+shape[-1]==R)
            def triangular(rank,v):
                n=min(rank,v)
                return n*(n+1)//2+max(0,v-rank)*rank
            def segment(z,p,r,o,g,tbl):
                result=0
                for b in range(6):
                    rank=dig(12,r,b)
                    t=dig(10,tbl,b)-dig(12,g,b)
                    if t<=0 or not rank: continue
                    a=t-1
                    k=a>>cl
                    n=min(rank,t)
                    off=triangular(rank,a)-triangular(rank,k<<cl)
                    v=vals[z+'_'+str(min(b,4))+'_'+str(k)]
                    d=(v>>(off*p))%(1<<(n*p))
                    result+=d<<(dig(12,o,b)*p)
                return result
            @lru_cache(None)
            def pivot(i):
                tbl=dig(60,vals[pq+'L'],i)
                a=segment(fZ,p,r,o,0,tbl)
                b=segment(cZ,cp,cr,co,g,tbl)
                nf=1<<(p-1)
                nc=1<<(cp-1)
                out=[]
                for _ in range(R):
                    out.append(((a% (2*nf))^nf)-nf+((((b%(2*nc))^nc)-nc)<<shift))
                    a>>=p
                    b>>=cp
                need(a==b==0)
                return out
            def mul(x,m):
                return [-v for v in x] if m&1 else x
            def twist(x,k):
                return mul(transform(x,shape,k//2),k)
            def vec(a):
                m=dig(24,vals[mq+'L'],a)
                out=mul(pivot((m>>1)%512),m)
                if m>>11:
                    out=[x+y for x,y in zip(out,mul(pivot((m>>11)-1),m>>10))]
                if gr:return out
                if 'imU' in definition:
                    z=int(src['IqO2'].split()[-2],16)
                    out=twist(out,dig(4,z,a))
                k=dig(4,vals['SdcL'],a)
                if k:
                    both=[x+y for x,y in zip(out,twist(out,k))]
                    need(all(v%2==0 for v in both))
                    out=[x//2 for x in both]
                    need(out==twist(out,k))
                if dig(1,vals['Zm_'+str(j)],a):
                    need(not any(out))
                return out
            matrix=[vec(a) for a in range(60 if gr else 428)]
            need(max(abs(x) for row in matrix for x in row)<=params['m'])
            U[j,side]=matrix
    return result

if __name__=='__main__':
    p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'upstream'/'H03-Solution.lean'
    res=load(p)
    for key,u in res['U'].items():
        print(key,res['shape'][key],sum(any(r) for r in u),len(u[0]),max(abs(v) for r in u for v in r))
    print('first words',res['rows'][:5])
