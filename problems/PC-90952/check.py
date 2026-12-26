"""Integer lower enclosure of the survival-weight certificate. Python 3."""
from math import isqrt

Q=10**32
R=1636*Q//1000
L=33*Q//1000
K=56418958354775628694807945156077  # floor(Q / sqrt(pi))
D=10**16
def atan_inv(x):
    return sum((-1)**k*Q//((2*k+1)*x**(2*k+1)) for k in range(30))
p=16*atan_inv(5)-4*atan_inv(239)
assert (K-10**7)**2*(p+1000) < Q**3 < (K+10**7)**2*(p-1000)

# Enclose S, C in units 1/Q. At most 9 in the exponential argument.
def vals(s):
    z=isqrt(Q**3//(4*s))
    u=Q**2//(4*s)
    t=Q
    e=g=t
    for j in range(1,71):
        t=(-t*u)//(Q*j)
        e+=t
        g+=t//(2*j+1)
    a=2*K*z*g//Q**2
    c=s*a//Q+isqrt(s*Q)*K*e//Q**2-(Q-a)//2
    return a-D,c-D

def main(N):
    # physical y=s/Q, recurrence on intervals of log(y)
    s=(Q+35)//36
    U=Q//36-Q//25000
    a,c=vals(s)
    count=0
    least=U
    while s<6*Q:
        b=s+s//N
        a1,c1=vals(b)
        lo=(b-s)*Q//b
        hi=(b-s)*Q//s+1
        f=Q-a1
        loss=(R+L)*f//Q+1
        floor=U-hi*loss//Q-1
        assert floor>0,(s,floor)
        least=min(least,floor)
        upper=a+2*D
        A=Q-(upper**2//Q+1)
        v=min(A,floor*Q//(2*L))
        assert v>=0
        U+=lo*(c+L*v//Q)//Q-hi*loss//Q-1
        count+=1
        s,a,c=b,a1,c1
    assert c>R+L
    print("ratio",N,"cells",count,"minimum times 1e6 >=",least*10**6//Q,
          "final C times 1000 >=",c*1000//Q)
if __name__=="__main__":
    main(20000)
