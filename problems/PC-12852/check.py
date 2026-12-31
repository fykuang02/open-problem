from fractions import Fraction as F
from math import comb
d=F(3,8)
a=F(46,100)
h=6+d
R=lambda q:1-d/2+2*q*q-F(1732,1000)*d*q/2
def test(q):
    t=R(q)
    z=h*(1+q*q)*t-2*t*t-h*h*q*q/2
    return (t, h*q/2-t, h*q*q-(1+q*q)*t,
            4*d*(1-q*q)**2*t-z*(4*q*q-d))
def bernstein(vals):
    # Convert values at j/6 first to Newton differences and then to powers.
    out=[F(0)]*7
    p=[F(1)]
    for k in range(7):
        if k:
            prev=p
            p=[F(0)]*(k+1)
            for i,t in enumerate(prev):
                p[i]-=t*(k-1)/k
                p[i+1]+=t*6/k
        for i,t in enumerate(p):out[i]+=vals[0]*t
        vals=[b-a for a,b in zip(vals,vals[1:])]
    return [sum(out[i]*comb(j,i)/comb(6,i) for i in range(j+1)) for j in range(7)]
assert 24*a*a-8*d*a-10*d-d*d<0
mins=[]
for j in range(54):
    columns=zip(*(test(a+F(j,100)+F(k,600)) for k in range(7)))
    coefs=[bernstein(list(v)) for v in columns]
    assert min(map(min,coefs))>0
    mins.append(list(map(min,coefs)))
print('positive Bernstein minima',*(min(c) for c in zip(*mins)))
print('upper bound',7+d)
