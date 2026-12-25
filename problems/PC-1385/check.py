"""Defective no-jump qubit. All arithmetic is rational."""
from fractions import Fraction as F
from math import factorial

def integ(r):
    return F(factorial(r),5**(r+1))

def moments(a,b,c=1):
    return [c*(a*a*integ(r)+2*a*b*integ(r+1)+b*b*integ(r+2)) for r in range(3)]

def cost(data):
    ans=F(0)
    prob=F(0)
    for a,b,c in data:
        z,y,x=moments(a,b,c)
        ans+=x-y*y/z
        prob+=z
    assert prob==1
    return ans

# pi = [[53,16],[16,13]]/66. Verify its stationary equation.
p,c,q=F(53,66),F(16,66),F(13,66)
assert p+q==1 and -p-4*c+9*q==0 and 2*p-5*c-2*q==0
j=9*q-p
assert j>0
# Q(t^2) = t^2 - 4t/5 + 2/25.
def residue(i):
    return integ(i+2)-F(4,5)*integ(i+1)+F(2,25)*integ(i)
assert residue(0)==residue(1)==0
c0=40*(1-2*c)*residue(2)
plus=cost([(0,2,9),(1,2,1)])
minus=cost([(1,-2,9),(0,-2,1)])
print("drift",j,"first residual",c0)
print("post-emission",plus,"post-absorption",minus)
print("stationary coefficient",plus*9*q+minus*p)
# R=integral of exp(Gt) pi exp(G^T t)
a0,a1,a2=integ(0),integ(1),integ(2)
u=4*(1-2*c)*a2
x=p*a0+4*(p-c)*a1+u
z=q*a0+4*(c-q)*a1+u
y=c*a0+2*(p-q)*a1+u
old=4*(x*z-y*y)/(z+9*x)
print("single-interval comparison (4715)",old)
for n in (1,2,10,100):
    print("n",n,"variance floor",c0+(n-1)*min(plus,minus))
assert c0>0 and plus>0 and minus>0
