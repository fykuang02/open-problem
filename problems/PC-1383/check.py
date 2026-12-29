"""Two algebraic stress tests, not an oscillator approximation of the physical bath."""
from itertools import product
# Discrete ordered triangular kernel. A size-two block tests memory at a repeated pole.
a=.43
R=lambda z:(a*z[0]+.12*z[1],a*z[1])
V=lambda j:(j+1j*(j%3),.5-2j*j)
L=lambda j,z:(j%4-1.5)*(z[0]+.32j*z[1])
add=lambda x,y:(x[0]+y[0],x[1]+y[1])
def step(z,n):
    for _ in range(n):
        z=R(z)
    return z
def block(start,end,z):
    old=step(z,end-start)
    new=(0j,0j)
    inside=0j
    for j in range(start,end):
        inside+=L(j,new)
        new=add(R(new),V(j))
    cross=sum(L(j,step(z,j-start)) for j in range(start,end))
    return add(old,new),inside+cross
H=9
direct=sum(L(j,step(V(i),j-i-1)) for j in range(H) for i in range(j))
for cut in product([0,1],repeat=H-1):
    z=(0j,0j);m=0;start=0
    for j,c in enumerate(cut+(1,),1):
        if c:
            z,u=block(start,j,z)
            m+=u
            start=j
    assert abs(m-direct)<1.e-10
print('consistent block partitions',2**(H-1))
# Power-boundedness cannot be assumed. A hidden growing eigenvalue and
# a unit-circle Jordan block are annihilated by either input or output.
def K(x):
    a,b,c,d,e=x
    return (2*a,b+c,c,d,.6*e)
for weight in [0.,.3,1.]:
    x=(1.,weight,0.,weight,1.)
    for n in range(45):
        assert abs(x[1]+x[4]-weight-.6**n)<1.e-12
        x=K(x)
    assert x[0]>10**12
print('hidden unstable eigenvalue and unexcited Jordan direction OK')
