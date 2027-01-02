"""Check the scale exponents and the two collision patches."""
from fractions import Fraction as F
from math import log, sqrt
from itertools import product

def dot(v,w):
    return sum(i*j for i,j in zip(v,w))
def add(v,w,b=1.):
    return [i+b*j for i,j in zip(v,w)]
def unit(v):
    return [i/sqrt(dot(v,v)) for i in v]
for d in (2,3):
    e=[1,0]+[0]*(d-2)
    f=[0,1]+[0]*(d-2)
    n=unit(add(e,f,-1))
    count=0
    for base,sign in [(e,-1),(f,1)]:
        for perturb in product((-.01,.01),repeat=3*d):
            v=add(base,perturb[:d])
            w=add(perturb[d:2*d],base,-1)
            m=unit(add(n,perturb[2*d:]))
            u=dot(add(v,w,-1),m)
            a,b=add(v,m,-u),add(w,m,u)
            assert abs(u)>1 and max(dot(x,x) for x in (a,b,v,w))<4
            assert sign*(a[0]**2+b[0]**2-v[0]**2-w[0]**2)>1
            assert abs(dot(a,a)+dot(b,b)-dot(v,v)-dot(w,w))<1e-12
            count+=1
    print('d, tested patch corners',d,count)
    for alpha,gamma,delta in [(F(d-1,2)-F(1,16),0,0),(F(1,16),0,F(d-1,d)-F(1,8)),(F(1,4),d-2,0)]:
        power=d+(alpha-d)*(2-delta)+1+gamma
        assert power==1-d+2*alpha+(d-alpha)*delta+gamma<0
        logs=[]
        A=16
        for j in range(4):
            B=A*A
            logs.append(round(-B*float(power)-2*(1+gamma)*log(B),2))
            # The two remainder ratios to the mass at scale B.
            assert log(B+1)-float(alpha)*(B*B-B)<0
            assert (float(alpha)-1)*B+A+log(A)-2*log(B)<0
            A=B
        assert all(s<t for s,t in zip(logs,logs[1:]))
        print('alpha, gamma, delta, power, log scales',alpha,gamma,delta,power,logs)
