"""Run weights, a small exact adsorption check and tilted-series diagnostics."""
from fractions import Fraction as F
from functools import lru_cache
from math import log, exp

@lru_cache(None)
def run(j,a,b,left=1,right=1):
    if not j:
        return F(1)
    total=j+a+b+(left*right if j==1 else j-2+left+right)
    return sum(run(k,a,0,left,0)*run(j-1-k,0,b,0,right) for k in range(j))/total

def weight(parts):
    x=F(1)
    for i,j in enumerate(parts):
        x*=run(j,int(i>0),int(i+1<len(parts)))
    return x

def direct(n):
    masks=[]
    for i in range(2*n):
        masks.append(sum(1<<j for j in range(2*n)
                         if abs(i//2-j//2)+abs(i%2-j%2)<=1))
    @lru_cache(None)
    def probabilities(v):
        if not v:
            return {0:F(1)}
        out={}
        for i in range(2*n):
            if (v>>i)&1:
                for m,x in probabilities(v & ~masks[i]).items():
                    k=m | (1<<i)
                    out[k]=out.get(k,F(0))+x/v.bit_count()
        return out
    ans=probabilities((1<<(2*n))-1)
    assert sum(ans.values())==1
    for mask,prob in ans.items():
        parts=[0]
        for j in range(n):
            if (mask>>(2*j))&3:
                parts[-1]+=1
            else:
                parts.append(0)
        assert weight(parts)==prob
    return len(ans)

print('labelled outcomes checked n=1..9', [direct(n) for n in range(1,10)])
w=[run(j,1,1) for j in range(1,4)]
print('first internal weights',*[str(x) for x in w])
assert w[0]*w[2]!=w[1]**2

def calc(tau,rho,J):
    c=[tau*log(float(run(j,1,1))) for j in range(1,J+1)]
    lo,hi=-20,4
    for _ in range(75):
        t=(lo+hi)/2
        a=[exp(x+j*t) for j,x in enumerate(c,1)]
        mean=sum(j*v for j,v in enumerate(a,1))/sum(a)
        if mean < (1-rho)/rho:
            lo=t
        else:
            hi=t
    return rho*log(sum(a))-(1-rho)*t
for rho in [.2,.3,.4]:
    for J in (70,120):
        g=lambda t:calc(t,rho,J)
        x,y=g(0),g(1)
        fun=lambda t:(1-t)*x+t*y-g(t)
        L,H=0.,1.
        for _ in range(40):
            a,b=(2*L+H)/3,(L+2*H)/3
            if fun(a)<fun(b):
                L=a
            else:
                H=b
        print('hole density',rho,'cutoff',J,'overlap rate estimate %.10g'%fun((L+H)/2))
