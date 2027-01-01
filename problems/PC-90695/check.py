from fractions import Fraction as F
from math import factorial
def sine(x,j):
    return sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(j+1))
def cosine(x,j):
    return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(j+1))
def exp_lower(x):
    total=term=F(1)
    for i in range(1,25):
        term=term*x/i
        total+=term
    return total
a=F(23,20)
H=F(23,2)
A=F(169,100)
b=F(5,4)
pl=F(157,50)
pu=F(22,7)
assert cosine(a,4)*2<sine(a,5)
assert cosine(a,5)>0
assert 2*(sine(a,4)/cosine(a,5)+cosine(a,4))/pl<A
z=4*sum(F((-2)**k,factorial(k)*(2*k+1)) for k in range(6))
assert 4*z*z>18
assert b**3<F(7,5)**2
# All intervals have width 1/400, extend through pi.
def majorant(x):
    excess=max(0,x-pl/2)
    return (1+excess)/2*A*(x-a)*min(x,pu/2)+(A+1)*excess
acc=0
scale=10**10
for k in range(460,1257):
    x,y=F(k,400),F(k+1,400)
    # -cos(t) increases up to pi. sin((t-.5)/2) increases throughout.
    low=H*(cosine(F(1,2),5)-cosine(x,8))-12*sine((y-F(1,2))/2,6)
    assert b*low>F(3,2)
    # Round the argument down to simplify the exponential series.
    arg=F((10000*b*low).__floor__(),10000)
    bound=majorant(y)/exp_lower(arg)
    acc+=-(-scale*bound).__floor__()
c=A/H+8*F(7,5)*F(acc,400*scale)
print("intervals",1257-460)
print("upper bound for 5c",5*c,"rounded",round(float(5*c),7))
assert 5*c<1
