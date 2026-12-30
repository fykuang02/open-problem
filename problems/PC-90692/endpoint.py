"""Four-disagreement bound. Exact Bernstein subdivision including all boundaries."""
from pathlib import Path
import sys,os,json,time
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from collections import defaultdict,Counter
from functools import lru_cache
from math import comb,factorial
import numpy as np
from verify import P,U,require,R
root=Path(__file__).resolve().parent
params=json.loads((root/'candidate-193.json').read_text())
b,h=params['B'],params['H']
def finite():
    import verify as v
    require((P,U)==(v.P,v.U))
    reps,ix,size=v.orbit()
    ww=[list(map(int,x.split()))for x in v.verified('he-shell-mass0.txt.data').splitlines()]
    low=min(r[-1]for r in ww)
    lo=np.array([l<<(e-low)for s,l,t,e in ww],dtype=object)*size
    hi=np.array([t<<(e-low)for s,l,t,e in ww],dtype=object)*size
    require(np.array_equal(reps,[r[0]for r in ww])and min(lo)>0 and min(hi-lo)>=0)
    den=sum(v.core({0:{0:1}},reps)*hi)
    require(den>0)
    for mask,target in [(3,2970)]:
        images=Counter(sum(1<<g[i]for i in v.bits(mask))for g in v.G)
        require(all(m<128 for m in images))
        x=v.core({m:{0:k}for m,k in images.items()},reps)
        top=sum(np.minimum(x*hi,x*lo))
        require(10**4*top>target*48*den)
        print('lower',mask,top*10**12//(48*den),flush=True)
    # Strip exactly the four bonds of the chosen square in the finite free ball.
    require(v.B[8]==(-1,-1,0))
    tab=Counter({0:1})
    for edge in [3,5,258,260]:
        tmp=Counter()
        for k,w in tab.items():
            tmp[k]+=(P+U)*w
            tmp[k^edge]-=(P-U)*w
        tab=tmp
    def stripped(mask):
        group=defaultdict(Counter)
        for t in v.G:
            for k,w in tab.items():
                a=sum(1<<t[j]for j in v.bits(k^mask))
                group[a&127][a>>7]+=w
        return v.core(group,reps)
    dz=stripped(0)
    require(min(dz)>0)
    yy=stripped(6)
    lower=R(sum(np.minimum(yy*lo,yy*hi)),sum(dz*hi))
    print('stripped diagonal lower',lower*10**12//1,flush=True)
    require(lower>R(282,10000))
class Poly:
    def __init__(self,z):
        self.x=z if type(z)==dict else {(0,0,0):int(z)}
    def __add__(self,o):
        if not isinstance(o,Poly):o=Poly(o)
        a=defaultdict(int,self.x)
        for i,v in o.x.items():a[i]+=v
        return Poly({i:v for i,v in a.items()if v})
    __radd__=__add__
    def __neg__(self):return Poly({i:-v for i,v in self.x.items()})
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return (-self)+o
    def __mul__(self,o):
        if not isinstance(o,Poly):o=Poly(o)
        a=defaultdict(int)
        for i,v in self.x.items():
            for j,w in o.x.items():
                a[tuple(x+y for x,y in zip(i,j))]+=v*w
        return Poly({i:v for i,v in a.items()if v})
    __rmul__=__mul__
    def __pow__(self,n):
        require(n>=0)
        p=Poly(1)
        for _ in range(n):p=p*self
        return p
g,d,q=(Poly({a:1})for a in [(1,0,0),(0,1,0),(0,0,1)])
def polynomials(c):
    basic=c*(1+g)-(h+b*g)*(1-g)
    # Restrict the nontrivial test to g <= 9/20, with d and q below g.
    require(c*(20+9)*20>(20*h+9*b)*(20-9)and 2*(b-h)*20**2<b*29**2)
    valid=[1000*g-297,9-20*g]
    x=(1+4*g+2*d+q)*U**4
    y=(1-q)*(U*P)**2
    z=(1-2*d+q)*(U*P)**2
    e=(1-4*g+2*d+q)*P**4
    S=x+4*y+2*z+e
    G=x-e
    D=x-2*z+e
    Q=x+2*z+e-4*y
    valid += [G-D,Q*S-D*D,2*G*G+D*D-Q*S,10000*D-282*S]
    p=1+2*d+q
    m=1-2*d+q
    L=1+4*g*g+2*d*d+q*q
    J=1-2*d*d+q*q
    f=L-2*d*p
    j=J-2*d*m

    # Five times the first elimination and twice the four-spin elimination.
    a=5*j*(1-q)
    v=5*f*(1-q)+2*d*(1-q)**2
    w=5*(j*(L-2*q*p)+f*(J-2*q*m))+2*(d*(1-q)*(J-2*q*m)+j*(1+q+4*g*g+2*d*d))
    y=2*g*j
    W=q+2*g*g+d*d
    left=a*p*(L-8*g*g)+v*m*J+w*(1-q*q)+4*y*g*(1-q)**2
    const=a*(L-4*g*p)+v*J-4*y*W
    even=w*(1+q-2*g)
    src=h+b*g
    A=c*left-src*(const+even)
    B=-2*src*(a*L-v*J+2*y*L)
    C=src*(even-const)
    return valid,basic,[A,B,C]
@lru_cache(None)
def monomial(n):
    # Conversion to degree-n Bernstein coefficients on [0,1/2], all times 2^n n!.
    return np.array([[comb(k,i)*factorial(i)*factorial(n-i)*2**(n-i)for i in range(n+1)]for k in range(n+1)],dtype=object)
def apply(m,t,j):
    v=np.moveaxis(t,j,0)
    a=m@v.reshape(len(v),-1)
    return np.moveaxis(a.reshape(v.shape),0,j)
def bern(vector):
    n=[max(k)for k in zip(*(exp for p in vector for exp in p.x))]
    w=np.zeros(tuple(x+1 for x in n)+(len(vector),),dtype=object)
    for j,p in enumerate(vector):
        for i,v in p.x.items():w[i+(j,)]=v
    for i,a in enumerate(n):
        w=apply(monomial(a),w,i)
    return w
@lru_cache(None)
def left(n):
    return np.array([[comb(k,i)*2**(n-k)for i in range(n+1)]for k in range(n+1)],dtype=object)
def split(t,j):
    if t.shape[j]==1:return t,t
    m=left(t.shape[j]-1)
    return apply(m,t,j),apply(m[::-1,::-1],t,j)
def good(data):

    return all(z>0 and 4*x*z>=y*y for x,y,z in data.reshape(-1,3))
def certify(c,maxdepth=48):
    valid,basic,target=polynomials(c)
    bins=Counter()
    def visit(conditions,bound,goal,level,path):
        active=[]
        for u in conditions:
            if u.max()<0:bins['empty']+=1;return
            if u.min()<0:active.append(u)
        if bound.min()>=0:bins['base']+=1;return
        if good(goal):bins['square']+=1;return
        if level>=maxdepth:
            print('failure',path,bins,flush=True)
            raise ArithmeticError('increase depth or weaken target')
        j=level%3
        b0,b1=split(bound,j)
        p0,p1=split(goal,j)
        pairs=[split(t,j)for t in active]
        visit([a for a,b in pairs],b0,p0,level+1,path+'0')
        visit([b for a,b in pairs],b1,p1,level+1,path+'1')
    visit([bern([x])for x in valid],bern([basic]),bern(target),0,'')
    print('Bernstein',c,bins,flush=True)

    return integrate(c)
def integrate(c):
    left,cut=R(297,1000),R(41,100)
    alpha=R(57,20)
    v=3+alpha*h/b
    def f(x):return 16*(1+8*x*x)-(v+alpha*x+9*x*x)**2
    require(h>0 and b>h and cut>left and min(f(left),f(cut))>0)
    require(256-2*alpha*alpha-36*v-108*alpha*left-972*left*left<0)
    require(2*(b-h)<b*(1+cut)**2)
    require((h+b*cut)*(1-cut)/(1+cut)<c*(1-alpha/10**6))
    t=R(P-U,P+U)
    l=sum(t**j/j for j in range(1,40,2))
    require(t**41/(41*(1-t*t))<R(1,10**27))
    step=R(1,6*c)+alpha/(2*(6*c)**2)
    require(alpha<6*c and step<R(1,10**6))
    beta=l+step
    print('refined endpoint floor x 10^21',beta*10**21//1,flush=True)
    return beta
if __name__=='__main__':
    finite()
    certify(4383300)
