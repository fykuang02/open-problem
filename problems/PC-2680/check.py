"""A three-level readout target, no laboratory data. Standard library."""
from math import pi, acos, sin, cos, sqrt, fsum
from cmath import exp

L = pi/2


def edges(j,q):
    # Cumulative sets |theta| <= u or |theta| >= v.
    gap = L*(q-j)/q
    if j == 0:
        return 0., L
    if j == q:
        z = acos(1/L)
        return z, z
    mid = acos(gap/(2*L*sin(gap/2)))
    return mid-gap/2, mid+gap/2


def pieces(q):
    left, right = [], []
    for j in range(q):
        a,b = edges(j,q)
        c,d = edges(j+1,q)
        assert a < c <= d < b
        left.append((a,c,j))
        right.append((d,b,j))
    pos = left+list(reversed(right))
    return [(-b,-a,j) for a,b,j in reversed(pos)]+pos


def sign(j,k):
    return (-1)**((j & k).bit_count())


for q in (2,4,8,16):
    pieces_q = pieces(q)
    errs = []
    for i in range(q):
        for k in range(i):
            for fun in [lambda x:x, sin, cos]:
                errs.append(abs(fsum((fun(b)-fun(a))*sign(j,i)*sign(j,k)
                                     for a,b,j in pieces_q)))
    assert max(errs)<1e-13
    merged=[]
    for a,b,j in pieces_q:
        if merged and merged[-1][0]==j:
            merged[-1][1]+=b-a
        else:
            merged.append([j,b-a])
    assert len(merged)==4*q-3
    print("colors",q,"max absolute moment error %.2g"%max(errs),
          "shortest interval/T after merging %.8f"%(min(t for j,t in merged)/pi))


def transfer(r,intervals):
    # State (Rydberg, shelf), rotating-frame time in units 1/Omega.
    A,B = 1+0j,0j
    for dt,s in intervals:
        d=r*s
        g=sqrt(1+d*d)
        c,t=cos(dt*g/2),-1j*sin(dt*g/2)/g
        phase=exp(-1j*d*dt/2)
        A,B=phase*((c+d*t)*A+t*B),phase*(t*A+(c-d*t)*B)
    assert abs(abs(A)**2+abs(B)**2-1)<1e-13
    return A,B


def wrong(r,seq):
    u,v=transfer(r,seq)
    a,b=transfer(-r,seq)
    # Total error on a PS basis input, no subtraction of nearly equal floats.
    ans=(abs(u)**2+abs(a)**2)/2+abs((v-b)/2)**2
    assert abs(ans+abs((v+b)/2)**2-1)<1e-13
    return ans


u,v=edges(1,2)
seq=[(L-v,1),(v-u,-1),(2*u,1),(v-u,-1),(L-v,1)]
assert abs(sum(t for t,s in seq)-pi)<1e-14
print("switch fractions",*[round(fsum(t for t,s in seq[:j])/pi,9) for j in range(1,5)])
print("J/Omega    unprotected  midpoint    balanced")
for r in (.01,.02,.05,.0945,.1,.2,.4):
    a,b,c=[wrong(r,s) for s in ([(pi,1)],[(L,1),(L,-1)],seq)]
    print("%.5f   %.7g   %.7g   %.7g"%(r,a,b,c))
    assert c < b < a
assert 15.9 < wrong(.02,seq)/wrong(.01,seq) < 16.1

# Use a safe upper approximation to zeta(3) by summation and integral bound.
z=fsum(i**(-3.) for i in range(1,1001))+0.5/1000**2
for q in (2,4,8):
    for ratio in (.002,.005,.008):
        x=8*pi*z*ratio
        delta=x/q**3+x*x/(1-x)
        print("q",q,"J/Omega",ratio,"x=%.7f site <= %.7g pair TV <= %.7g"%
              (x,delta**2,2*delta**2))
