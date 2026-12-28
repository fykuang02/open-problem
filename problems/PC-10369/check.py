"""Directed rational inequalities for PC-10369. Python standard library."""
from fractions import Fraction as F
from math import factorial

P,Q=F(3141592653589,10**12),F(3141592653590,10**12)
scale=10**17

def floor(x):
    return F(int((x*scale)//1),scale)


def logunit(x):
    assert 1<=x<=2
    a=(x-1)/(x+1)
    t=sum(2*a**j/j for j in range(1,41,2))
    return floor(t), -floor(-(t+2*a**41/(41*(1-a*a))))


lo2,hi2=logunit(F(2))


def logpair(x):
    assert x>0
    k=0
    while x<1:
        x*=2
        k-=1
    while x>2:
        x/=2
        k+=1
    lo,hi=logunit(x)
    return lo+min(k*lo2,k*hi2),hi+max(k*lo2,k*hi2)


def expminus(x):
    # Alternating tail decreasing from order 3 here.
    lo=sum((-x)**j/factorial(j) for j in range(50))
    hi=lo+x**50/factorial(50)
    return floor(lo),-floor(-hi)


def poisson(r):
    a,b=expminus(r)
    return [(a*r**j/factorial(j),b*r**j/factorial(j)) for j in range(24)]


# Lower bound from even count of terms in the alternating Catalan series.
tree=4*sum(F((-1)**k,(2*k+1)**2) for k in range(400))/Q
p=[(2/Q**2-4/P**3,2/P**2-4/Q**3),
   (F(1,4)-1/(2*P)-3/P**2+12/Q**3,F(1,4)-1/(2*Q)-3/Q**2+12/P**3),
   (F(3,8)+1/Q-12/P**3,F(3,8)+1/P-12/Q**3)]
p.append((1-sum(x[1] for x in p),1-sum(x[0] for x in p)))
assert all(0<l<h<1 for l,h in p)


def bounds(r,y,full=True):
    q=poisson(r)
    raw=sum(-l*logpair(u)[1] for l,u in q)
    if full:
        diff=F(0)
        for k in range(-3,20):
            l,u=[sum(p[j][a]*q[k+j][a] for j in range(4) if k+j>=0)
                 for a in (0,1)]
            diff+=-u*logpair(l)[0]
        assert q[20][1] <= F(1,500000)**2 and r/21 < F(1,4)
        diff+=F(1,250000)
    else:
        # Unit uniform dither, then continuous Gaussian entropy.
        e=F(271828182846,10**11)
        diff=logpair(2*Q*e*(r+F(9,4)+F(1,12)))[1]/2
    cap=logpair(1+y+y*y+y**3)[1]-r*logpair(y)[0]
    gap=tree+raw-diff-cap
    def lower(x):
        return (10**8*x)//1
    print('rho',r,'lower(tree, raw), upper(diff, stable), lower(gap) in 1e-8')
    print(lower(tree),lower(raw),-lower(-diff),-lower(-cap),lower(gap))
    assert gap>F(1,2000)


bounds(F(2447,1000), F(5,2))
bounds(F(263,100), F(7,2), False)
