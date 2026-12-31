from fractions import Fraction as F
import hashlib,json,sys,math
from pathlib import Path
from functools import lru_cache
url="https://raw.githubusercontent.com/21iridescent/pc-90028-torus-dipoles-v4/b15dcff64bf7aaf02a52809d44baf2fdc9def01d/certificate.json"
if len(sys.argv)==2:
    raw=Path(sys.argv[1]).read_bytes()
else:
    from urllib.request import urlopen
    raw=urlopen(url,timeout=30).read()
assert hashlib.sha256(raw).hexdigest()=="1d6e3c97c298765335df8d986c5f724e741083f7cab26a84fb2d555af674b4aa"
data=json.loads(raw)
a=F(11,4)
eta=F(2,5)
tau=F(1,10**7)
Q2=(1+tau)**2-(eta-tau)**2
def pol(k):
    return [F((-1)**i,2**k*math.factorial(i)*math.factorial(k-i))*math.prod(F(2*k+1-2*j,2) for j in range(k-i)) for i in range(k+1)]
def basis(s):
    out=[]
    for c in range(6):
        for k in range(int(s==0 and c>0),5):
            p=pol(k)
            if s==0 and c:p[0]=0
            out.append((c,p))
    return out
G=[F(1)]
for k in range(12):G.append(G[-1]*F(2*k+1,2))
@lru_cache(None)
def entry(i,j,h):
    tot=F(0)
    for s in (0,1):
        B=basis(s)
        mat=data[f'S{s}_rat']
        assert len(B)==len(mat)
        for r,(c,u) in enumerate(B):
            if c!=i:continue
            for z,(d,v) in enumerate(B):
                if d!=j:continue
                tot+=F(mat[r][z])*sum(x*y*G[m+n+s+h] for m,x in enumerate(u) for n,y in enumerate(v))
    return tot
def diag(x):
    def val(ch,h):
        return sum(w*z*entry(i,j,h) for i,w in ch for j,z in ch)
    return 2*a*(val([(1,1),(2,x)],0)+4*a*a/3*(Q2*val([(0,1),(3,x)],1)+val([(0,eta),(4,1),(5,x)],1)))
c=diag(0)
b=(diag(1)-diag(-1))/2
d=diag(1)-b-c
print('coefficients of sqrt(pi) times diagonal upper bound',*(format(float(j),'.8f') for j in (c,b,d)))
assert d>0 and max(diag(-1),diag(1))<F('40.55')*F('1.7724')
assert F('1.7724')**2 < F('3.14159')
M=1+2*tau
assert 2*M**2+2*(2*tau*(1+tau)+tau**2)<F('2.000002')
assert F(264,2000)*tau/(1-tau)+2*tau/(F('0.079')*(1-tau))<F(4,10**6)
cap=F('82.031')
for r,mx in [('0.2397',0),('0.249',1),('0.25',2),('0.255',3),('0.26',7)]:
    t=F(r)**-3
    u=eta-M*(F(r)/2+F(4,10**6))
    price=t*t/20-(F('2.000002')-3*u*u/4)*t-F('40.55')
    assert t>40 and u>0 and (mx+1)*price>cap
    print(r,'pair budget debit %.6f'%float(price),'count <=',mx)
t=F('0.24')**-3
rem=cap-(t*t/20-F('2.000002')*t-F('40.55'))
assert (1-2*tau)**2-2*rem/t-3*tau>F('.844')
print("close pair dot product > 0.844")
