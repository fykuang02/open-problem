"""Rational certificate implementing Wang's sphere inequality with new weights."""
from fractions import Fraction as F
from math import isqrt
A=F(1319,200)
B=3*A/(4*A-3)
E=F(9,8)-F(9,64)/(F(9,8)-B)
U=10**12
def up(x):return -((-x).__floor__())
def ceildiv(x,y):return -((-x)//y)
def rootup(x):return isqrt(x-1)+1 if x else 0
def atan(k,n):return sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n))
PI=F(31415926535,10**10)
assert 16*atan(5,10)-4*atan(239,5)>PI
s19=isqrt(19*U**2)
c1=F(13*U-s19-1,30*U)
c2=F(13*U+s19,30*U)
Y=F(4035583,10**6)
assert (13*U+s19+1)**2 < Y*(13*U-s19-1)**2
def det(x):
    j=F(9,8)-x*A-(1-x)*E
    k=F(9,8)-B
    return (A+B*(x+(1-x)*Y))*(j*k-F(9,64))+x*(A*A*k+2*F(3,8)*A*B+B*B*j)
assert det(0)==det(1)==0 and det(F(1,2))>0
print('A B E and middle Bernstein coefficient',A,B,E,2*det(F(1,2)))
# cos(j*pi/16), interval values in units 1/U.
v=[(U,U),(-U,-U)]
for _ in range(4):
    h=[(isqrt((U+l)*U//2),rootup((U+r)*U//2)) for l,r in v]
    assert h[-1]==(0,0)
    v=h+[(-r,-l) for l,r in reversed(h[:-1])]
cs=[ceildiv(U+r,2) for l,r in v]
assert len(cs)==17 and cs[0]==U and cs[-1]==0
def avg(m,n,p,N):
    aa,bb,dd=[up(U*t) for t in [m+n,m-F(1,2),p]]
    res=0
    for i in range(N):
        X=N*N-i*i
        a=U+ceildiv(aa*X,N*N)
        b=U+ceildiv(bb*(X if bb>=0 else X-2*i-1),N*N)
        d=ceildiv(dd*X,N*N)
        assert a>=b>0
        if d==0:
            res+=U**2//rootup(a*b)
            continue
        h=min(131*U**2//(100*a),2*U**2//(a+b),99*U*(U+isqrt((a+d)*U**2//d))//(200*a))
        S=U+2*d*h//U
        main=S*U//rootup((a+d)*(b+d))
        ct=0
        for j,C in enumerate(cs):
            r=b+ceildiv((a-b)*C,U)
            D=U**4+4*d*h*(U**2-h*r)
            assert D>0
            ct+=(1 if j in (0,16) else 2)*ceildiv(2*d*h*h,S*U+isqrt(D))
        res+=main-ceildiv(ct,32)
    return F(res,U*N)
def interval(l,r,g,N):
    u=F(1500,l+r) if r else F(0)
    v=u*l*r/10**6 if r else F(3*l,2000)
    s=F(g,10000)
    t=F(9,8)-F(9,64)/(F(9,8)-s)
    assert 0<s<1 and t>0
    slow=u*c1*avg(u/A,u/s,u/E-u/A,N) if u else 0
    fast=v*c2*avg(v/B,v/t,0,N) if v else 0
    return 4*PI*(slow+fast)
if __name__=='__main__':
    ends=[0,250,405,505,585,647,700,740,775,785,795,805,815,825,835,845,865,900,950,1020,1130,1300,1590,2090,0]
    params=[9999,9316,8968,8732,8550,8407,8292,8200,8145,8121,8097,8073,8049,8025,8001,7965,7899,7799,7660,7457,7154,6690,5988,1]
    assert ends[:-1]==sorted(set(ends[:-1])) and len(params)==len(ends)-1
    values=[]
    for l,r,g in zip(ends,ends[1:],params):
        N=16384 if 775<=l<835 else 4096
        val=interval(l,r,g,N)
        values.append(val)
        print(l,r or 'inf',N,int(10**8*val),flush=True)
    assert min(values)>F(56035,10000)
    print('Minimum in units of 1e-8 rounded down',int(10**8*min(values)))
