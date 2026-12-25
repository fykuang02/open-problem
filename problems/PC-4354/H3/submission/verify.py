"""Six integer endpoint checks for H3, using the same tests as Lean's finW.
Pass a directory with the four official source files or use inputs.py --fetch.
"""
from fractions import Fraction as F
from pathlib import Path
import re,sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from inputs import ROOT,DEFAULT,need,public_files

OLD=F(17817,25000)
ENERGY=F(11271,15625)
T=F(12791,156250)
A=F(231542,10**6)

def parse(xs):
    s=xs['H03-Solution.lean']
    need('428 60 1220 455 233 false :=' in s[20293],'table dimensions and sign')
    offset=256*(455-428)
    rows=[]
    for j in range(3):
        pattern=f'iv_boundV shd (Zm := Zm_{j})'
        [iv]=[l for l in s if pattern in l]
        p={k:int(v,0) for k,v in re.findall(r'\((\w+) := (0x[0-9a-f]+|\d+)\)',iv)}
        lo=p['q1']-p['q2']
        hi=p['p1']-p['p2']
        L,H,R=p['L'],p['H'],p['Res']
        need(hi-lo==L>0,'positive width')
        [lm]=[l for l in s if l.startswith(f'def Lm_{j} ')]
        h,w,q,shift,lg=(int(x,0) for x in lm.split()[-6:-1])
        need(H==h==1<<(w-1) and p['w']==w and shift+q<w,'digit lengths')
        need(F(p['tn'],p['td'])==F(10359241281,125000000000) and F(p['en'],p['ed'])==OLD,'old settings')
        # The ten half-digits are the final five packed pairs in Lm.
        index,rem=divmod(offset,2**lg)
        need(index==108 and rem==0,'last chunk')
        [line]=[l for l in s if l.startswith(f'def Lq_{j}_{index} ')]
        raw=int(line.split()[-1],16)
        need(raw.bit_length()<=10*q,'chunk size')
        for i in (0,1):
            values=[]
            for k in range(5):
                z=(raw>>(2*q*k))%2**(2*q)
                halves=[H+(((z>>(q*b))%2**q)<<shift)-2**(q+shift-1) for b in (0,1)]
                need(all(0<=v<2**w for v in halves),'packing')
                encoded=halves[0]+(halves[1]<<w)
                values.append((encoded>>(i*w))%2**w-H)
            rows.append(dict(cell=j,digit=i,mu16=[lo,hi],L=L,Res=R,centered=values))
    return rows

def margin(row,t,u):
    # Energy cap is -u. All variables of this expression are integers.
    a,b,c,d,f=row['centered']
    tn,td=t.numerator,t.denominator
    en,ed=u.numerator,u.denominator
    return row['L']*((16*c*tn+(16*a+7*b)*td)*(8*ed)+16*d*en*td)-128*row['Res']*td*ed

def check(rows):
    need(len(rows)==6,'six endpoints')
    need(F(3606723,5000000)-F(3,5000000)==ENERGY,'energy slack')
    need(F(84,9)<=F(152,16),'upper mu')
    for r,(j,i) in zip(rows,((j,i) for j in range(3) for i in range(2)),strict=True):
        need((r['cell'],r['digit'])==(j,i),'indices')
        need(r['mu16']==[[-64,16],[16,36],[36,152]][j],'interval')
        need(r['L']==r['mu16'][1]-r['mu16'][0] and r['Res']>=0,'width and residual')
        a,b,c,d,e=r['centered']
        need(c>0 and d>=0 and d+e==0,'signs of finW')
        need(margin(r,F(10359241281,125000000000),OLD)>=0,'original bound')
        gap=margin(r,T,ENERGY)
        need(gap>0,'new integer inequality')
        print('cell',j,'digit',i,'positive slack',gap)
    B=2*T*T
    need(B==F(163609681,12207031250),'density')
    need(A**2-4*B==F(484337,6250000000000)>0,'amplitude')
    print('t <=',T,'P <=',B,'A < 231542/1000000')
    print('PASS six exact finW inequalities and strict amplitude conversion.')
    print('Uses the original field interval, Gram and residual theorems and the H13 energy theorem.')

def main():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT
    rows=parse(public_files(path))
    need(json.loads((ROOT/'endpoints.json').read_bytes())==rows,'saved endpoint data')
    check(rows)

if __name__=='__main__':main()
