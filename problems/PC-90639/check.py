"""Finite conflict transfer in doubled center coordinates. No external code."""
from math import exp, log, factorial
from fractions import Fraction as F


def advance(state,step):
    x,y,q = state
    a,b,c = step
    if q:
        a,b = b,a
    return x+a,y+b,q^c


def relation(k,state):
    x,y,q = state
    if q:
        return int(max(abs(x),abs(y))<=k-1)
    if not x and not y:
        return -1
    return int(not y and abs(x)<=2*k-2)


def endpoint(k):
    shifts = list(range(1-k,k,2))
    labels = [(x,y,1) for x in shifts for y in shifts]
    labels += [(2*i,0,0) for i in range(1-k,k) if i]
    D=len(labels)
    assert D==k*k+2*k-2
    # Checking the relation against actual intersections of site sets.
    def sites(z):
        x,y,q=z
        return {(x,y+i) if q else (x+i,y) for i in shifts}
    root=sites((0,0,0))
    rows=[]
    for a in labels:
        for j,b in enumerate(labels):
            ab=advance(a,b)
            ab_rel=relation(k,ab)
            assert (ab_rel!=0)==bool(sites(ab)&root)
            row=[[],[],[]]
            if ab_rel>=0:
                for l,c in enumerate(labels):
                    abc=advance(ab,c)
                    end=relation(k,abc)
                    if k==7:
                        assert (end!=0)==bool(sites(abc)&root)
                    if end>=0:
                        row[ab_rel+end].append(D*j+l)
            rows.append(row)
    x=[1]*len(rows)
    for _ in range(22):
        y=[6*sum(x[i] for i in a)+3*sum(x[i] for i in b)+2*sum(x[i] for i in c)
           for a,b,c in rows]
        assert all(u or not v for u,v in zip(x,y))
        x,y=y,x
    upper=max(F(u,6*v) for u,v in zip(x,y) if v)
    cap=F(upper*10**6//1+1,10**6)
    assert cap<D-1
    a,b=cap.numerator,cap.denominator
    z=exp(float(cap)*log(float(cap))-(float(cap)+1)*log(float(cap)-1))
    print("k",k,"D",D,"growth <",cap,"activity estimate %.8f"%z)
    return cap


def log_bounds(x):
    # z_c(h)=1/(h-1)*(1+1/(h-1))**h. Use partial sum with even index.
    return sum((-1)**(i+1)*x**i/i for i in range(1,9))


if __name__=="__main__":
    for k in (3,5,7,8):
        h=endpoint(k)
        x=1/(h-1)
        t=h*log_bounds(x)
        a=b=F(1)
        for i in range(1,19):
            a=a*t/i
            b+=a
        z0=x*b
        if k==7:
            assert z0>F(60799,1000000)
        print("rigorous lower bound on endpoint",z0*1000000//1,"/ 1000000")
    for k in range(2,21):
        q=[F(k-abs(i),k) for i in range(1-k,k)]
        assert sum(q_i*q_i for q_i in q)/k==F(2*k*k+1,3*k*k)
        assert sum(q_i**3 for q_i in q)/k==F(k*k+1,2*k*k)
    e_lower=sum((F(1,factorial(i)) for i in range(13)),F(0))
    assert F(3276,1000)**4 * F(91,192)<e_lower**4
