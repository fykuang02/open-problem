from fractions import Fraction as F
from math import isqrt, factorial
def atan(n,m):
    return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(m))
lo=16*atan(5,14)-4*atan(239,7)
hi=16*atan(5,15)-4*atan(239,6)
assert lo<hi<F(3141593,10**6)
D=10**12
def cos_bounds(j,N):
    x=lo*j/N
    v=sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(15))
    err=(hi-lo)+F(22,7)**30/factorial(30)
    return ((v-err)*D//1, -(-(v+err)*D//1))
N=512
z=[cos_bounds(j,N) for j in range(N+1)]
ap=am=jp=jm=up=um=0
for i,(xl,xh) in enumerate(z):
    for j,(yl,yh) in enumerate(z):
        l=427*D//1000-2*(xh+yh)
        h=427*D//1000-2*(xl+yl)
        w=(1 if i in (0,N) else 2)*(1 if j in (0,N) else 2)
        up+=w*max(h,0)
        um+=w*max(-l,0)
        if max(i,j)<N:
            jp+=max(l,0)
            ap+=isqrt(max(l,0)*D)
        if min(i,j)>0:
            jm+=max(-h,0)
            am+=isqrt(max(-h,0)*D)
scale=N*N*D
e=hi**2/(2*N*N)
u,v=F(up,4*scale)+e,F(um,4*scale)+e
assert v<F(620759,10**6)
assert F(jp,scale)>F(104,100) and F(jm,scale)>F(617,1000)
assert F(104,100)>F(1019,1000)**2 and F(617,1000)>F(785,1000)**2
assert F(23573,1019)+F(13427,785)<41
assert 6*F(ap*am,scale**2)**2/(u*v)>F(103,100)
cost=2*F(103,4100)**2
assert hi*(F(427,1000)*F(4,5)+2*v-cost)/16<F(31060,100000)
print('512 x 512 cells, rational bounds')
print('J-minus < 0.620759, commutator source > 1.03, error coefficient < 41')
print('kinetic penalty >',cost)
print('ordinary BKT temperature / t < 0.31060')
