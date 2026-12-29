from math import exp,cos,pi,isclose
from itertools import product
# L=2 directed-positive-axis convention with two parallel bonds per pair.
S=list(product((-1,1),repeat=8))
M=list(map(sum,S))
B=[sum((1 if (x+3*j)%5 else -1)*s[x]*s[x^(1<<j)]
       for x in range(8) for j in range(3)) for s in S]
K=[[sum(a*b for a,b in zip(s,t)) for t in S] for s in S]
def law(u):
    w=[.56*b+u*m for b,m in zip(B,M)]
    h=max(w)
    w=[exp(x-h) for x in w]
    Z=sum(w)
    return [x/Z for x in w]
zero=law(0)
def m(u):
    return sum(a*b for a,b in zip(law(u),M))
def leaves(a,b):
    c=(a+b)/2
    l=b-a
    if 32*l*(m(c+32*l)-m(c-32*l))<=1:
        return [(a,b)]
    return leaves(a,c)+leaves(c,b)
def hist(u):
    p=law(u)
    h=[0.0]*14
    for i,row in enumerate(K):
        for j,t in enumerate(row):
            h[(t+8)//2]+=p[i]*p[j]
            h[9+abs(t)//2]+=zero[i]*p[j]
    return h
r=6
ls=leaves(0,0.7)
ang=[(i+.5)*pi/r for i in range(r)]
for a,b in (ls[0],ls[len(ls)//2],ls[-1]):
    grid=[hist((a+b+(b-a)*cos(t))/2) for t in ang]
    for t in (0,.49,1.5,pi):
        w=[(1+2*sum(cos(j*t)*cos(j*x) for j in range(1,r)))/r for x in ang]
        interp=[sum(v*y for v,y in zip(w,col)) for col in zip(*grid)]
        ref=hist((a+b+(b-a)*cos(t))/2)
        assert sum(abs(x-y) for x,y in zip(interp,ref))<1e-8
        assert isclose(sum(ref),2,abs_tol=1e-10)
print('adaptive leaves',len(ls),'sampled leaves 3, nodes per leaf',r)
print('two histograms, 12 validation fields: combined L1 error < 1e-8')
