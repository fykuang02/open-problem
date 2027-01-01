"""Strict scalar checks. No numerical optimizer or linear algebra packages."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
here=Path(__file__).resolve().parent
rho=Q(7,8)
upper={rho:Q('-.731892'),Q('3/4'):Q('-.868677209'),Q(1):Q('-.480223122')}
lo=Q('-.813065')
L=(lo-upper[Q(3,4)])*8
R=(upper[1]-lo)*8
rt=Q('1.4142135623731')
a0=Q('.218818897')
def check(q):
    if not q:raise ArithmeticError
check(0<rt and rt*rt>2 and 0<L<R<4)
def entries(src,caps):
    def load(name,sha):
        b=(src/name).read_bytes()
        check(hashlib.sha256(b).hexdigest()==sha);return json.loads(b)
    z=load('lines.json','8ab2cbb2e6c0280c51532e68d5f240b93cc594602b7d9c6918bc42845a912f47')
    g=load('inputs.json','4968d82e0602e1ae1bbfcf93837ccb82e9d7895e989efd11baa29abcd1cf244d')
    y=json.loads((here/caps).read_bytes())
    def get(name):
        _,a,b,e,d=y[name]
        check(a>=0 and b>=0 and e>=0 and d>0)
        return Q(a+b,d),Q(e,d)
    rows=[]
    for f,case in zip(z['families'],g['families']):
        for i,(a,b,l,v) in enumerate(f):
            u,k=get(case['ends'][i])
            j,h=get(case['ends'][i+1])
            m,t=get(case['middles'][i])
            rows.append((Q(a),Q(b),Q(l),tuple(Q(c) for c,_ in v),
                         (u,m+(u+j)/2,j),(k,t+(k+h)/2,h)))
    check(len(rows)==7 and len(y)==19)
    return rows
def B(a,b,x,y,v):
    p=(x-a)/(b-a);q=(y-a)/(b-a)
    return (1-p)*(1-q)*v[0]+(p+q-2*p*q)*v[1]+p*q*v[2]
def peak(u,v,w):
    return max(u,w) if v<=max(u,w) else u+(v-u)**2/(2*v-u-w)
def strips(rows):
    t={L,R}
    for a,b,*_ in rows:
        t.update(x for x in [a,b] if L<x<R)
    for n in upper:
        for m in upper:
            if n>=m:continue
            x=(upper[n]-upper[m])/(n-m)
            if L<x<R:t.add(x)
    return list(zip(sorted(t),sorted(t)[1:]))
def maximum(row,r,s,q):
    a,b,l,c,j,t=row
    check(a<=r<s<=b and l>0 and q>=0)
    n=min(upper,key=lambda u:upper[u]-(r+s)/2*(u-rho))
    def cost(x,y):
        v=(upper[n]-(x+y)/2*(n-rho)-B(a,b,x,y,c))
        # Using the upper rational for sqrt(2) on the entire zero-twist
        # contribution is safe when v >= 0. If v<0 replace the multiplier
        # by a smaller positive one.
        return (2*(rt if v>=0 else Q('1.414213562373'))*v + 2*q*B(a,b,x,y,j)
                +rt*q*q*(2+B(a,b,x,y,t))/4)/l + rt*q*q/16
    return peak(cost(r,r),cost(r,s),cost(s,s))
check(Q('1.414213562373')**2<2)
def summary(rows,q,allrows=False):
    # Use one source row on each mu interval to cover both radius endpoints.
    out=[]
    for a,b in strips(rows):
        use=[]
        for i,row in enumerate(rows):
            if row[0]<=a<b<=row[1]:
                base=maximum(row,a,b,0)
                val=maximum(row,a,b,q)
                if base<a0:use.append((val,i))
        check(use)
        v,i=min(use)
        if allrows:print(i,a,b,round(float(v),8),round(float((v-a0)/q),5) if q else '-')
        out.append((v,a,b,i))
    return max(out)
if __name__=='__main__':
    rows=entries(Path(sys.argv[1]),'costs.json')
    check(len(strips(rows))==11)
    # Each chosen row also satisfies the strict q=0 check (see summary).
    # The fourth claim and the same-row q=0 test give the linear chord.
    for s,bound in [('0',a0),('.025',Q('.228294')),('.04',Q('.235055')),
                    ('.04',a0+Q('.04')*Q('.406')),('.06',Q('.245858'))]:
        q=Q(s)
        v,a,b,i=summary(rows,q)
        check(v<bound)
        print('Q <=',q,'strict cap',bound,'on all 11 intervals, PASS')
