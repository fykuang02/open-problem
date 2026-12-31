from fractions import Fraction as F

count = 0
for n in range(1,19):
    L=n+1
    sites=range(1,L)
    def f(x,y):
        return min(F(y,x),F(L-y,L-x))
    def G(y):
        return F(2*y*(L-y),L)
    for x in sites:
        for y in sites:
            if f(x,y)-(f(x,y+1)+f(x,y-1))/2 != (1/G(x) if x==y else 0):
                raise ValueError("Green identity")
        # The variance bound is linear in the input list.
        for z in sites:
            s=F(0)
            for y in sites:
                b=F(2*(y<=x),x)+F(2*(y>=x),L-x)
                s+=G(y)*f(y,z)*b*b
            if s>32*f(x,z) or f(x,z)<F(min(z,L-z),L):
                raise ValueError("profile")
            count+=1
print("PASS exact tent and variance bounds:", count)

count=0
for L in range(2,50):
    for width in range(1,L//2+1):
        def h(y):
            return min(F(1), F(y,width), F(L-y,width))
        for y in range(1,L):
            if 2*h(y) < h(y+1)+h(y-1) or abs(h(y+1)-h(y-1))>F(2,width):
                raise ValueError("taper")
            if 1-h(y) != F(max(0,width-y)+max(0,width-(L-y)),width):
                raise ValueError("boundary layers")
            count+=1
print("PASS tapered-mass identities:",count)
