"""Exact rational certification of the large-center inequality in README.md."""
from fractions import Fraction as Q
from math import factorial

C = 7
J = 6
def exp_upper(x):
    # from term 24 onward, successive ratios are <= x/25
    assert 0 <= x <= 7
    return sum(x**i/factorial(i) for i in range(24)) + x**24/factorial(24)/(1-x/25)

def cell(d, step):
    # Rounded upward caps and downward rewards. r is the empty-sector weight.
    x=d+step
    caps=[x**i/factorial(i) for i in range(J+1)]
    caps.append(exp_upper(x)-sum(caps))
    acc=Q(0)
    den=Q(1)
    out=[(Q(1),Q(0))]
    for j in range(1,J+2):
        den+=caps[j]
        acc+=caps[j]*max(0,1-Q(8)/(1+d)/(j+1))
        out.append((1/den,acc/den))
    return out

def hull(lines):
    # Lower envelope of a*t+b for increasing t >= 0. Slopes decreasing.
    out=[]
    for a,b in sorted(set(lines),reverse=True):
        while out:
            p,q,left=out[-1]
            if a==p:
                if b>=q:break
                out.pop()
                continue
            t=(b-q)/(p-a)
            if t<=left:
                out.pop()
                continue
            out.append((a,b,t))
            break
        else: out.append((a,b,Q(0)))
    return out

def evaluate(lines,t):
    for a,b,left in reversed(lines):
        if left<=t:return a*t+b
    raise AssertionError

def certify():
    ds=25
    hs=50
    ls=40
    low=hull([line for i in range(3*ds) for line in cell(Q(i,ds),Q(1,ds))])
    high=hull([line for i in range(3*ds,7*ds) for line in cell(Q(i,ds),Q(1,ds))])
    margin=Q(100)
    for i in range(2*hs,8*hs):
        h=Q(i,hs)
        H=h+Q(1,hs)
        B=8/h-1
        F=sum(B**j/factorial(j)*max(0,H/(j+1)-1) for j in range(1,7))
        U=Q(21,4)*(h-Q(1,2))
        for j in range(ls):
            l,r=Q(j,ls),Q(j+1,ls)
            a=evaluate(low,r*U)/r
            g=evaluate(high,r*U)/r
            bounds=[a,l*a+(1-l)*g,r*a+(1-r)*g]
            if l<=Q(1,2):bounds.append(g)
            margin=min(margin,min(bounds)-F)
            assert min(bounds)>F,(i,j,float(min(bounds)-F))
    print('D intervals:',7*ds,' H x ell cells:',6*hs*ls)
    print('lower envelopes (low, high):',len(low),len(high))
    print('certified uniform margin >=',str(Q(int(10000*margin),10000)))
    print('PASS')
if __name__=='__main__':certify()
