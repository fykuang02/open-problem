from collections import defaultdict
from itertools import product
from math import exp, sqrt
C=range(2)
coins=list(product(C,repeat=2))
def paths(A):
    B=defaultdict(complex)
    for (s,t,u,v),z in A.items():
        x,y,c=s
        X,Y,d=t
        u+=s==t
        for a,b in coins:
            xx,XX=x+2*a-1,X+2*b-1
            for m,n in coins:
                yy,YY=y+2*m-1,Y+2*n-1
                vv=(v+(2*m-1)*abs(xx)+(2*n-1)*abs(XX))
                sign=(-1)**(a*(c+m)+b*(d+n))
                B[(xx,yy,m),(XX,YY,n),u,vv]+=z*sign
    return {k:z for k,z in B.items() if z}
def poly(A,wt):
    grouped=defaultdict(list)
    for (s,t,u,v),z in A.items():
        grouped[s,t].append((u,v,z))
    out=defaultdict(complex)
    for (s,t),lst in grouped.items():
        h=wt(s,t)
        if not h: continue
        for a,b,z in lst:
            for p,q,w in lst:
                out[a-p,b-q]+=z*w.conjugate()*h
    return {k:v for k,v in out.items() if v}
A={((0,0,i),(0,0,j),0,0):1j**(i+j) for i,j in coins}

for step in range(1,4):
    A=paths(A)
    assert poly(A,lambda s,t:1)=={(0,0):4*16**step}
    assert not poly(A,lambda s,t:s[1]+t[1])
    if step<3:
        assert not poly(A,lambda s,t:abs(s[0])>2)
def four(p,q,c,sine=False):
    return {(i*p,j*q):c*(i*j if sine else 1) for i in (-1,1) for j in (-1,1)}
def edge(s,t):
    return max(abs(s[0]),abs(t[0]))<=2
loss=poly(A,lambda s,t:abs(s[0])>2)
assert loss=={(0,0):4096,(0,2):512,(0,-2):512,**four(1,2,192),**four(2,2,64)}
moment=poly(A,lambda s,t:(s[1]+t[1])*edge(s,t))
assert moment=={**four(1,2,448,True),**four(1,4,64,True),**four(2,4,64,True)}
print("All Fourier coefficients agree for leakage and edge moment")
weights={}
for y in range(-6,7,2):
    p=poly(A,lambda s,t:(s[1]+t[1]==y and edge(s,t)))
    if y==6:
        terms=[sum(z for (u,v),z in p.items() if v%3==i) for i in range(3)]
        assert (terms[0]-terms[1]).real>0 and terms[1]==terms[2]
    a,b,c=[sum(z*1j**u for (u,v),z in p.items() if v%3==i) for i in range(3)]
    assert b==c.conjugate() and a.imag==0
    weights[y]=(int(a.real-b.real), int(-b.imag))
assert list(weights.values())==[(160,32),(704,0),(2576,-288),(3040,0),(2576,288),(704,0),(160,-32)]
print("Y -> coefficients of 1,sqrt(3) before normalization",weights)
def score(g):
    return sum(y*(a+b*sqrt(3))*exp(-2*g*y) for y,(a,b) in weights.items())
lo,hi=0.01,0.015
assert score(lo)>0>score(hi)
for _ in range(50):
    m=(lo+hi)/2
    if score(m)>0: lo=m
    else: hi=m
print(f"gamma_y at reversal approximately {m:.10f}")
