"""Direct parity-pair audit for H17/transport/check_bound.py, independent of packed product."""
from fractions import Fraction
from math import isqrt

def coeff(R):
    atoms=[[],[]]
    for dx in range(-isqrt(R),isqrt(R)+1):
        for dy in range(-isqrt(R),isqrt(R)+1):
            h=R-dx*dx-dy*dy
            if h>0: atoms[(dx-dy)&1].append((dx,dy,h))
    even,odd=atoms
    H=J=0
    for a,b,u in even:
        for c,d,v in odd:
            x,y=abs(a-c),abs(b-d)
            if y>x:x,y=y,x
            steps=10*y + (1 if x-y==1 else 7*(x-y)-2)
            H+=u*v
            J+=u*v*(steps*steps)
    Z=sum(w*w for p in atoms for _,_,w in p)
    return 4*H,Z,4*J

def check():
    prev=800
    high=25000
    den=1000000
    vals=[]
    print('lo,hi,N,H,Z,J,left_numerator,right_numerator,left_bound,right_bound')
    for t in range(16):
        lo=prev
        hi=min(high,lo+lo//4)
        # R is nearest positive integer to 1 + 1,700,000/(lo+hi).
        q,r=divmod(1700000,lo+hi)
        R=1+q+int(2*r>lo+hi or (2*r==lo+hi and (1+q)%2==1))
        if not 0<lo<hi<=high: raise ArithmeticError(t)
        H,Z,J=coeff(R)
        def margin(x):
            A=4*(x*H-(x+den)*Z)*den
            B=J*x*x
            numerator=A*1000000000-B*64141584
            if min(numerator,B)<=0: raise ArithmeticError((t,x))
            val=Fraction(A,B)
            vals.append((val,t+1,x))
            return numerator,val
        L,l=margin(lo)
        T,h=margin(hi)
        print(lo,hi,R,H,Z,J,L,T,'%.12f'%l,'%.12f'%h,sep=',')
        prev=hi
    if prev!=high or 8*high*1000000000<=3*64141584*den: raise ArithmeticError(prev)
    v,t,x=min(vals)
    print('Min bound',v,'at row',t,'point',x,'distance',v-Fraction(64141584,1000000000))
    print('All 16 contiguous intervals passed with 32 strict margins.')

if __name__=='__main__':
    check()
