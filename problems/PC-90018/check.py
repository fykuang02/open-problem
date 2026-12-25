"""Inverse-square chain. Integer enclosures for the two-run wall correction.
Uses the FK recursion and tile/transfer strategy from Zhang and Cui (#1386).
"""
from fractions import Fraction as R
from math import isqrt, ceil

if not __debug__:
    raise RuntimeError("Do not optimize out the certificate checks")

B, N, d = R(27,10), 77400, 84
S = 10**48

def prod(x,y):
    return (x*y+S-1)//S

def power(x,n):
    assert n>=0 and x>=0
    a=S
    while n:
        if n&1:
            a=prod(a,x)
        x=prod(x,x)
        n//=2
    return a

def exp_bound(cost, high=True):
    # e^-x between 1-x and 1/(1+x), then square 76 times
    a=B*cost/2**76
    assert 0<=a<1
    z=ceil(S/(1+a)) if high else int(S*(1-a))
    for _ in range(76):
        z=prod(z,z) if high else (z*z)//S
    return z

def transfer(correct):
    pref=[R(0)]
    for k in range(1,d+1):
        pref.append(pref[-1]+R(1,k*k)-R(1,(d+1)**2))
    single=[None]+[exp_bound(x) for x in pref[1:]]
    reserve=[exp_bound((pref[d]-x)/2) if correct else S for x in pref]
    rows=[[]]
    for a in range(1,d+1):
        row=[]
        for b in range(d+1):
            t=min(d,a+b)
            row.append((exp_bound(pref[t]-pref[a]),prod(single[a],reserve[t])))
        rows.append(row)
    def action(v):
        out=[[]]
        for a in range(1,d+1):
            z=v[1][a]
            out.append([(S-1+i*u+j*z)//S for (i,j),u
                        in zip(rows[a],v[min(d,a+1)])])
        return out
    return action

def seed():
    nu=9*N//200
    assert 200*nu==9*N and d<nu<N/2
    # tile weights, using a rational upper bound on zeta(2)
    z=sum(R(1,i*i) for i in range(1,1001))+R(1,1000)
    w=[exp_bound(2*sum(min(j,k)*R(1,k*k) for k in range(1,j+1))
                 +2*j*(z-sum(R(1,k*k) for k in range(1,j+1))),False)
       for j in range(1,17)]
    H=1+R(sum(w),S)
    low=S+int(sum(t/H**j for j,t in enumerate(w,1)))
    assert S<low<=S*H
    A=transfer(True)
    M=transfer(False)
    v=[[]]+[[S]*(d+1) for _ in range(d)]
    for _ in range(3*d):
        v=A(v)
    pairs=[(x,y) for a,b in zip(v,A(v)) for x,y in zip(a,b)]
    high=max((S*y+x-1)//x for x,y in pairs)
    assert all(high*x>=S*y>0 for x,y in pairs)
    for _ in range(d-1):
        v=M(v)
    # Direct rational verification of the smooth power.
    t=R(d+1,nu+1)
    lo,hi=0,S
    while hi-lo>1:
        m=(lo+hi)//2
        if R(m,S)**10 >= t**27:
            hi=m
        else:
            lo=m
    assert R(hi,S)**10>=t**27
    a=R(d,2*d+2)+R(nu,nu+1)-R(nu,N-nu+1)
    p=2*R(hi,S)*R(exp_bound(a),S)*R(v[1][0],S)
    p*=R(power(ceil(S*R(high,low)),N-4*d),S)*R(power(ceil(S*R(S,low)),4*d-16),S)
    print("N, d, nu",N,d,nu)
    print("rate bounds on grid 10^48",high,low)
    print("seed upper bound x 10^12",ceil(10**12*p))
    assert p<R(28,10**6)

def ratio(g,p,D,C):
    assert R(82,100)<=g<=R(91,100) and C>D+6 and D>=6
    h=5-4*g+R(1,1000)
    k=int(B*g*g*1024)
    s=R(k,1024)
    assert 1<s<=B*g*g
    def f(r):
        x=2*h/(h+r)
        assert 0<x<1
        v=ceil(S*x)
        for _ in range(10):
            v=1+isqrt(S*v)
        return R(power(v,k),S)
    L=2+4*sum(min(1,2*f(2*j)) for j in range(1,13))
    L+=4*(h+24)*f(24)/(s-1)
    E=2*(h+D-1)*f(D-1)/(s-1)
    return E+L*C*p+D*(D+1)*p+(2*C)**6*p**5/720

seed()
g,p=R(91,100),R(28,10**6)
print("D C floor(10^8*g_next) ceil(10^12*p_next)")
for D,C in [(28,1164),(34,1657),(42,2453),(48,3631),(56,5374),
            (62,7955),(68,12246),(70,18127),(74,27906),(76,42960)]:
    p=R(ceil(10**12*p*ratio(g,p,D,C)),10**12)
    g=R(int(g*10**8*(1-R(D+10,2*C))),10**8)
    print(D,C,int(g*10**8),int(p*10**12))
G=R(84,100)
r=ratio(G,p,180,40001)
print("tail ratio ceiling x 10^6",ceil(r*10**6))
assert g*(1-R(3*95,40000))>G
assert r<R(3,5) and R(3,2)**6*R(3,5)**5<1
print("PASS")
